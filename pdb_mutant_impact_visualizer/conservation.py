
"""EBI BLAST+ and Clustal Omega conservation analysis with explicit coordinates.

This reports alignment-column observations (coverage, residue frequencies and
Shannon entropy). It intentionally does not relabel a home-made score as a
ConSurf grade or as a validated functional-impact prediction.
"""

from __future__ import annotations

import gzip
import math
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from typing import Any

import requests

from .models import Mutation

EBI_BASE = "https://www.ebi.ac.uk/Tools/services/rest"
SIFTS_XML_BASE = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"
DBFETCH_URL = "https://www.ebi.ac.uk/Tools/dbfetch/dbfetch"

GET_MAX_ATTEMPTS = 5
GET_MAX_BACKOFF_SECONDS = 30.0
GET_MAX_RETRY_AFTER_SECONDS = 60.0


class ConservationError(RuntimeError):
    """Conservation failure with any submitted EBI job IDs retained."""

    def __init__(
        self,
        message: str,
        *,
        metadata: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.metadata: dict[str, Any] = dict(metadata or {})

    def __str__(self) -> str:
        message = super().__str__()

        job_labels = (
            ("blast_job_id", "BLAST"),
            ("clustalo_job_id", "Clustal Omega"),
        )
        submitted = [
            f"{label}={self.metadata[key]}"
            for key, label in job_labels
            if self.metadata.get(key)
        ]

        if submitted:
            return (
                f"{message} Submitted EBI job IDs: "
                + "; ".join(submitted)
            )

        return message


def _retry_delay(
    response: requests.Response | None,
    attempt: int,
) -> float:
    """Calculate a bounded delay, respecting Retry-After when available."""
    if response is not None:
        retry_after = getattr(response, "headers", {}).get("Retry-After")

        if retry_after:
            try:
                return min(
                    GET_MAX_RETRY_AFTER_SECONDS,
                    max(0.0, float(retry_after)),
                )
            except (TypeError, ValueError):
                try:
                    retry_time = parsedate_to_datetime(retry_after)

                    if retry_time.tzinfo is None:
                        retry_time = retry_time.replace(tzinfo=timezone.utc)

                    delay = (
                        retry_time - datetime.now(timezone.utc)
                    ).total_seconds()

                    return min(
                        GET_MAX_RETRY_AFTER_SECONDS,
                        max(0.0, delay),
                    )
                except (TypeError, ValueError, OverflowError):
                    pass

    return min(GET_MAX_BACKOFF_SECONDS, 2.0 ** attempt)


def _is_nested_rate_limit(response: requests.Response) -> bool:
    """Detect an upstream rate-limit error wrapped in another HTTP response."""
    body = getattr(response, "text", "")[:5000].lower()

    indicators = (
        "rate_limit_exceeded",
        "http 429",
        "status code 429",
        "maximum 10 requests/second",
        "too many requests",
    )

    return any(indicator in body for indicator in indicators)


def _get_with_retry(
    url: str,
    session: requests.Session,
    *,
    params: dict[str, Any] | None = None,
    timeout: tuple[int, int] = (15, 60),
    max_attempts: int = GET_MAX_ATTEMPTS,
) -> requests.Response:
    """Perform a GET with bounded retries for transient service failures.

    Only GET requests use this helper. Job submissions use POST and must
    never be automatically repeated after an ambiguous submission failure.
    """
    if max_attempts < 1:
        raise ValueError("max_attempts must be at least 1.")

    for attempt in range(max_attempts):
        response: requests.Response | None = None

        try:
            if params is None:
                response = session.get(url, timeout=timeout)
            else:
                response = session.get(
                    url,
                    params=params,
                    timeout=timeout,
                )

            status_code = getattr(response, "status_code", 200)
            response_text = getattr(response, "text", "")

            nested_rate_limit = _is_nested_rate_limit(response)

            retryable = (
                status_code == 429
                or status_code >= 500
                or nested_rate_limit
            )

            if not retryable:
                response.raise_for_status()
                return response

            if attempt == max_attempts - 1:
                detail = response_text[:1500]
                raise requests.HTTPError(
                    f"GET request failed after {max_attempts} attempts. "
                    f"HTTP {status_code}: {detail}",
                    response=response,
                )

        except (requests.Timeout, requests.ConnectionError):
            if attempt == max_attempts - 1:
                raise

        if attempt < max_attempts - 1:
            time.sleep(_retry_delay(response, attempt))

    raise ConservationError(
        f"GET request failed after {max_attempts} attempts: {url}"
    )


def _get_json(url: str, session: requests.Session) -> dict[str, Any]:
    try:
        response = _get_with_retry(url, session)
        payload = response.json()

        if not isinstance(payload, dict):
            raise ConservationError(
                f"Expected a JSON object from {url}."
            )

        return payload

    except (requests.RequestException, ValueError) as exc:
        raise ConservationError(
            f"Could not retrieve mapping data from {url}: {exc}"
        ) from exc



def _sifts_xml_sources(pdb_id: str) -> tuple[tuple[str, str], ...]:
    """Return preferred and fallback SIFTS XML locations."""
    normalized = pdb_id.strip().lower()

    if len(normalized) < 3:
        raise ConservationError(
            f"Invalid PDB identifier for SIFTS lookup: {pdb_id!r}."
        )

    return (
        (
            "remediated_xml",
            f"{SIFTS_XML_BASE}/xml_remediated/{normalized}.xml.gz",
        ),
        (
            "legacy_xml",
            f"{SIFTS_XML_BASE}/xml/{normalized}.xml.gz",
        ),
        (
            "legacy_split_xml",
            f"{SIFTS_XML_BASE}/split_xml/"
            f"{normalized[1:3]}/{normalized}.xml.gz",
        ),
    )


def _xml_local_name(tag: str) -> str:
    """Return an XML element name without its namespace."""
    return tag.rsplit("}", 1)[-1]


def _load_sifts_xml(
    pdb_id: str,
    session: requests.Session,
) -> tuple[ET.Element, str, str, str | None]:
    """Retrieve and parse residue-level SIFTS XML with explicit fallback."""
    failures: list[str] = []

    for source, url in _sifts_xml_sources(pdb_id):
        try:
            response = _get_with_retry(
                url,
                session,
                timeout=(15, 60),
                max_attempts=3,
            )

            xml_bytes = gzip.decompress(response.content)
            root = ET.fromstring(xml_bytes)

            if _xml_local_name(root.tag) != "entry":
                raise ConservationError(
                    f"Unexpected XML root element at {url}."
                )

            return root, source, url, root.attrib.get("date")

        except (
            requests.RequestException,
            OSError,
            EOFError,
            ET.ParseError,
            ValueError,
            ConservationError,
        ) as exc:
            failures.append(
                f"{source}: {type(exc).__name__}: {str(exc)[:200]}"
            )

    raise ConservationError(
        f"Could not retrieve usable residue-level SIFTS XML for "
        f"{pdb_id}. Attempted remediated and legacy sources: "
        + "; ".join(failures)
    )


def _map_pdb_residue_to_uniprot_details(
    pdb_id: str,
    chain: str,
    residue_number: int,
    insertion_code: str = "",
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Resolve one exact PDB author residue using residue-level SIFTS XML.

    No arithmetic interpolation is performed. The PDB author residue
    identifier, including its insertion code, must match an individual
    PDB cross-reference in the XML.
    """
    if isinstance(residue_number, bool) or not isinstance(residue_number, int):
        raise ConservationError("PDB author residue number must be an integer.")

    insertion = (insertion_code or "").strip().upper()

    if len(insertion) > 1:
        raise ConservationError(
            "PDB insertion code must contain at most one character."
        )

    pdb_id_normalized = pdb_id.strip().lower()
    chain_normalized = str(chain).strip()

    if not chain_normalized:
        raise ConservationError("PDB chain identifier cannot be empty.")

    author_residue = f"{residue_number}{insertion}"
    client = session or requests.Session()

    root, source, url, entry_date = _load_sifts_xml(
        pdb_id_normalized,
        client,
    )

    # A candidate is uniquely identified by the exact PDB and UniProt
    # residue cross-references within the same XML residue record.
    candidates: dict[
        tuple[str, int, str, str],
        dict[str, Any],
    ] = {}

    for residue in root.iter():
        if _xml_local_name(residue.tag) != "residue":
            continue

        cross_references = [
            child
            for child in residue
            if _xml_local_name(child.tag) == "crossRefDb"
        ]

        pdb_references = [
            reference
            for reference in cross_references
            if reference.attrib.get("dbSource", "").casefold() == "pdb"
            and reference.attrib.get("dbCoordSys", "").casefold()
            == "pdbresnum"
            and reference.attrib.get("dbAccessionId", "").casefold()
            == pdb_id_normalized
            and reference.attrib.get("dbChainId") == chain_normalized
        ]

        if not pdb_references:
            continue

        for pdb_reference in pdb_references:
            author_value = str(
                pdb_reference.attrib.get("dbResNum") or ""
            ).strip()

            match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", author_value)

            if match is None:
                continue

            mapped_number = int(match.group(1))
            mapped_insertion = match.group(2).upper()

            if (
                mapped_number != residue_number
                or mapped_insertion != insertion
            ):
                continue

            uniprot_references = [
                reference
                for reference in cross_references
                if reference.attrib.get("dbSource", "").casefold()
                == "uniprot"
            ]

            for uniprot_reference in uniprot_references:
                accession = str(
                    uniprot_reference.attrib.get("dbAccessionId") or ""
                ).strip()
                position_text = str(
                    uniprot_reference.attrib.get("dbResNum") or ""
                ).strip()

                try:
                    uniprot_position = int(position_text)
                except (TypeError, ValueError):
                    continue

                if not accession or uniprot_position < 1:
                    continue

                pdb_residue_name = str(
                    pdb_reference.attrib.get("dbResName") or ""
                ).strip().upper()

                uniprot_residue = str(
                    uniprot_reference.attrib.get("dbResName") or ""
                ).strip().upper()

                key = (
                    accession,
                    uniprot_position,
                    pdb_residue_name,
                    uniprot_residue,
                )

                candidates[key] = {
                    "mapping_method": "sifts_residue_level_xml",
                    "mapping_source": source,
                    "mapping_url": url,
                    "sifts_entry_date": entry_date,
                    "pdb_chain": chain_normalized,
                    "pdb_author_residue": author_residue,
                    "pdb_residue_name": pdb_residue_name or None,
                    "uniprot_accession": accession,
                    "uniprot_position": uniprot_position,
                    "uniprot_residue": uniprot_residue or None,
                }

    if len(candidates) != 1:
        raise ConservationError(
            f"Could not map {pdb_id_normalized.upper()} chain "
            f"{chain_normalized} residue {author_residue} to exactly "
            "one UniProt residue through SIFTS. "
            f"Found {len(candidates)} unambiguous candidates. "
            "Supply an explicit UniProt accession and position if "
            "you have a curated mapping."
        )

    return next(iter(candidates.values()))


def map_pdb_residue_to_uniprot(
    pdb_id: str,
    chain: str,
    residue_number: int,
    insertion_code: str = "",
    session: requests.Session | None = None,
) -> tuple[str, int]:
    """Resolve PDB author numbering through exact SIFTS residue records.

    The public tuple return format is retained for compatibility.
    """
    mapping = _map_pdb_residue_to_uniprot_details(
        pdb_id,
        chain,
        residue_number,
        insertion_code,
        session=session,
    )

    return (
        str(mapping["uniprot_accession"]),
        int(mapping["uniprot_position"]),
    )


def fetch_uniprot_sequence(
    accession: str,
    session: requests.Session | None = None,
) -> tuple[str, str]:
    if not re.fullmatch(r"[A-Z0-9_-]+", accession, flags=re.I):
        raise ConservationError("Invalid UniProt accession format.")

    client = session or requests.Session()

    try:
        response = _get_with_retry(
            UNIPROT_FASTA.format(accession=accession),
            client,
        )
    except requests.RequestException as exc:
        raise ConservationError(
            f"Could not fetch UniProt sequence {accession}: {exc}"
        ) from exc

    entries = parse_fasta(response.text)

    if len(entries) != 1 or not entries[0][1]:
        raise ConservationError(
            f"UniProt did not return one usable sequence for {accession}."
        )

    return entries[0]


def parse_fasta(text: str) -> list[tuple[str, str]]:
    entries: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []

    for line in text.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if header is not None:
                entries.append((header, "".join(sequence).upper()))

            header = line[1:]
            sequence = []

        elif header is None:
            raise ConservationError(
                "Malformed FASTA: sequence text appeared before a header."
            )

        else:
            sequence.append(line)

    if header is not None:
        entries.append((header, "".join(sequence).upper()))

    return entries


def _submit(
    tool: str,
    email: str,
    session: requests.Session,
    **params: Any,
) -> str:
    """Submit exactly one job; never automatically retry POST submissions."""
    try:
        response = session.post(
            f"{EBI_BASE}/{tool}/run",
            data={"email": email, **params},
            timeout=(15, 60),
        )
        response.raise_for_status()

    except requests.RequestException as exc:
        error_response = getattr(exc, "response", None)
        detail = (
            error_response.text[:1500]
            if error_response is not None
            else str(exc)
        )
        status = (
            error_response.status_code
            if error_response is not None
            else "unknown"
        )

        raise ConservationError(
            f"Could not submit {tool} job (HTTP {status}): {detail}"
        ) from exc

    job_id = response.text.strip()

    if not job_id or " " in job_id:
        raise ConservationError(
            f"EBI returned an invalid {tool} job ID: {job_id!r}"
        )

    return job_id


def _wait(
    tool: str,
    job_id: str,
    timeout_s: int,
    interval_s: int,
    session: requests.Session,
) -> None:
    """Poll a submitted EBI job with a monotonic timeout."""
    if timeout_s < 0:
        raise ValueError("timeout_s must not be negative.")

    if interval_s < 1:
        raise ValueError("poll_interval_s must be at least 1 second.")

    deadline = time.monotonic() + timeout_s

    while True:
        try:
            response = _get_with_retry(
                f"{EBI_BASE}/{tool}/status/{job_id}",
                session,
                timeout=(15, 60),
            )

        except requests.RequestException as exc:
            raise ConservationError(
                f"Could not poll EBI {tool} job {job_id}: {exc}"
            ) from exc

        status = response.text.strip().upper()

        if status == "FINISHED":
            return

        if status not in {"RUNNING", "QUEUED", "PENDING"}:
            raise ConservationError(
                f"EBI {tool} job {job_id} ended with status {status!r}."
            )

        remaining = deadline - time.monotonic()

        if remaining <= 0:
            break

        time.sleep(min(interval_s, remaining))

    raise ConservationError(
        f"EBI {tool} job {job_id} timed out after {timeout_s} seconds."
    )


def _result(
    tool: str,
    job_id: str,
    kind: str,
    session: requests.Session,
) -> str:
    try:
        response = _get_with_retry(
            f"{EBI_BASE}/{tool}/result/{job_id}/{kind}",
            session,
            timeout=(15, 120),
        )

    except requests.RequestException as exc:
        raise ConservationError(
            f"Could not retrieve {tool} {kind} output: {exc}"
        ) from exc

    return response.text


def _fetch_homologs(
    accessions: list[str],
    session: requests.Session,
) -> str:
    try:
        response = _get_with_retry(
            DBFETCH_URL,
            session,
            params={
                "db": "uniprotkb",
                "id": ",".join(accessions),
                "format": "fasta",
                "style": "raw",
            },
            timeout=(15, 120),
        )

    except requests.RequestException as exc:
        raise ConservationError(
            f"Could not retrieve homolog sequences from EBI Dbfetch: {exc}"
        ) from exc

    return response.text


def alignment_column_metrics(
    aligned_fasta: str,
    query_accession: str,
    query_position: int,
) -> dict[str, Any]:
    entries = parse_fasta(aligned_fasta)

    def _matches(header: str) -> bool:
        tokens = re.split(r"[|\s]", header)
        return (
            query_accession in tokens
            or header.split()[0] == query_accession
        )

    query = next(
        (seq for header, seq in entries if _matches(header)),
        None,
    )

    if query is None:
        raise ConservationError(
            f"Query accession {query_accession} was absent from the MSA."
        )

    if query_position < 1:
        raise ConservationError("UniProt positions start at 1.")

    seen = 0
    column = None

    for index, amino_acid in enumerate(query):
        if amino_acid != "-":
            seen += 1

            if seen == query_position:
                column = index
                break

    if column is None:
        raise ConservationError(
            f"UniProt position {query_position} exceeds "
            f"aligned query length {seen}."
        )

    residues = [
        seq[column]
        for _, seq in entries
        if len(seq) > column and seq[column] not in {"-", "."}
    ]

    if not residues:
        raise ConservationError(
            "The alignment column contains no amino acids."
        )

    counts = Counter(residues)
    n = len(residues)

    entropy = -sum(
        (count / n) * math.log2(count / n)
        for count in counts.values()
    )

    return {
        "query_accession": query_accession,
        "query_position_uniprot": query_position,
        "query_amino_acid": query[column],
        "aligned_sequence_count": len(entries),
        "column_coverage_count": n,
        "residue_counts": dict(sorted(counts.items())),
        "shannon_entropy_bits": round(entropy, 6),
        "method": (
            "Observed amino-acid frequencies and Shannon entropy at "
            "the Clustal Omega MSA column; not a ConSurf grade or "
            "pathogenicity score."
        ),
    }


def analyze_conservation(
    pdb_id: str,
    chain: str,
    mutation: Mutation,
    email: str,
    *,
    uniprot_accession: str | None = None,
    uniprot_position: int | None = None,
    insertion_code: str = "",
    max_hits: int = 30,
    timeout_s: int = 600,
    poll_interval_s: int = 10,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    if (uniprot_accession is None) != (uniprot_position is None):
        raise ConservationError(
            "Supply both a UniProt accession and position, "
            "or leave both unset for automatic SIFTS mapping."
        )

    if uniprot_accession is not None:
        uniprot_accession = uniprot_accession.strip()
        if not uniprot_accession:
            raise ConservationError("UniProt accession cannot be empty.")

    if uniprot_position is not None and (
        isinstance(uniprot_position, bool)
        or not isinstance(uniprot_position, int)
        or uniprot_position < 1
    ):
        raise ConservationError(
            "UniProt position must be a positive 1-based integer."
        )

    if not email or "@" not in email:
        raise ConservationError(
            "A contact email is required for programmatic "
            "EMBL-EBI job submission."
        )

    if max_hits < 2 or max_hits > 100:
        raise ValueError("max_hits must be between 2 and 100.")

    client = session or requests.Session()

    if uniprot_accession is None:
        if not pdb_id:
            raise ConservationError(
                "Automatic SIFTS mapping requires a PDB identifier. "
                "For an uploaded structure, supply a curated UniProt "
                "accession and position."
            )

        mapping_details = _map_pdb_residue_to_uniprot_details(
            pdb_id,
            chain,
            mutation.position,
            insertion_code,
            session=client,
        )
        uniprot_accession = str(mapping_details["uniprot_accession"])
        uniprot_position = int(mapping_details["uniprot_position"])

    else:
        assert uniprot_position is not None
        insertion = (insertion_code or "").strip().upper()

        mapping_details = {
            "mapping_method": "explicit_user_mapping",
            "mapping_source": "user_supplied",
            "mapping_url": None,
            "sifts_entry_date": None,
            "pdb_chain": chain,
            "pdb_author_residue": f"{mutation.position}{insertion}",
            "pdb_residue_name": None,
            "uniprot_accession": uniprot_accession,
            "uniprot_position": uniprot_position,
            "uniprot_residue": None,
        }

    assert uniprot_position is not None

    if uniprot_position < 1:
        raise ConservationError("UniProt positions start at 1.")

    header, sequence = fetch_uniprot_sequence(
        uniprot_accession,
        client,
    )

    if uniprot_position > len(sequence):
        raise ConservationError(
            f"UniProt position {uniprot_position} exceeds "
            f"{uniprot_accession} length {len(sequence)}."
        )

    fasta_residue = sequence[uniprot_position - 1]
    sifts_residue = mapping_details.get("uniprot_residue")

    if (
        isinstance(sifts_residue, str)
        and len(sifts_residue) == 1
        and sifts_residue in "ACDEFGHIKLMNPQRSTVWY"
        and sifts_residue != fasta_residue
    ):
        raise ConservationError(
            f"SIFTS maps {uniprot_accession}:{uniprot_position} "
            f"to {sifts_residue}, but the UniProt FASTA contains "
            f"{fasta_residue}. The residue-level mapping is inconsistent."
        )

    if fasta_residue != mutation.wild_type:
        raise ConservationError(
            f"Curated UniProt mapping points to "
            f"{fasta_residue} at "
            f"{uniprot_accession}:{uniprot_position}, "
            f"not mutation wild-type {mutation.wild_type}. "
            "Check isoform and residue mapping."
        )

    mapping_details["uniprot_fasta_residue"] = fasta_residue

    if mapping_details.get("uniprot_residue") is None:
        mapping_details["uniprot_residue"] = fasta_residue

    submitted_jobs: dict[str, Any] = {}

    try:
        blast_id = _submit(
            "ncbiblast",
            email,
            client,
            program="blastp",
            database="uniprotkb_swissprot",
            stype="protein",
            sequence=sequence,
            alignments=next(
                limit
                for limit in (5, 10, 20, 50, 100)
                if limit >= max_hits
            ),
        )
        submitted_jobs["blast_job_id"] = blast_id

        _wait(
            "ncbiblast",
            blast_id,
            timeout_s,
            poll_interval_s,
            client,
        )

        accessions = [
            line.strip().split(":")[-1]
            for line in _result(
                "ncbiblast",
                blast_id,
                "accs",
                client,
            ).splitlines()
            if line.strip()
        ]

        accessions = list(
            dict.fromkeys([uniprot_accession, *accessions])
        )[:max_hits]

        fasta = _fetch_homologs(accessions, client)
        fetched = parse_fasta(fasta)

        if len(fetched) < 2:
            raise ConservationError(
                f"Dbfetch returned {len(fetched)} sequences; "
                "at least two are required for alignment."
            )

        clustal_id = _submit(
            "clustalo",
            email,
            client,
            sequence=fasta,
            stype="protein",
            outfmt="fa",
        )
        submitted_jobs["clustalo_job_id"] = clustal_id

        _wait(
            "clustalo",
            clustal_id,
            timeout_s,
            poll_interval_s,
            client,
        )

        aligned = _result(
            "clustalo",
            clustal_id,
            "aln-fasta",
            client,
        )

        metrics = alignment_column_metrics(
            aligned,
            uniprot_accession,
            uniprot_position,
        )

        metrics.update({
            "mapping": mapping_details,
            "uniprot_fasta_header": header,
            "blast_job_id": blast_id,
            "clustalo_job_id": clustal_id,
            "requested_homolog_count": len(accessions),
            "actual_sequence_count": len(fetched),
            "msa_fasta": aligned,
        })

        return metrics

    except ConservationError as exc:
        exc.metadata.update(submitted_jobs)
        raise
