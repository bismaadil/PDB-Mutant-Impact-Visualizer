
import gzip
import xml.etree.ElementTree as ET

import requests
import pytest

from pdb_mutant_impact_visualizer.conservation import (
    ConservationError,
    _get_with_retry,
    _submit,
    alignment_column_metrics,
    analyze_conservation,
    map_pdb_residue_to_uniprot,
    _map_pdb_residue_to_uniprot_details,
)
from pdb_mutant_impact_visualizer.models import Mutation


def test_alignment_column_metrics_reports_counts_and_entropy():
    aligned = (
        ">sp|P12345|QUERY\n"
        "AC-D\n"
        ">sp|P2|HIT\n"
        "AT-D\n"
        ">sp|P3|HIT\n"
        "AT-D\n"
    )

    metrics = alignment_column_metrics(aligned, "P12345", 2)

    assert metrics["query_amino_acid"] == "C"
    assert metrics["column_coverage_count"] == 3
    assert metrics["residue_counts"] == {"C": 1, "T": 2}
    assert metrics["shannon_entropy_bits"] == pytest.approx(0.918296)
    assert "not a ConSurf grade" in metrics["method"]


class Response:
    """Small requests.Response-like object for isolated tests."""

    def __init__(
        self,
        payload=None,
        status_code=200,
        text="",
        headers=None,
    ):
        self.payload = payload
        self.status_code = status_code
        self.text = text
        self.headers = headers or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(
                f"HTTP {self.status_code}",
                response=self,
            )

    def json(self):
        return self.payload




class SiftsXMLResponse:
    """Compressed SIFTS XML response for offline tests."""

    def __init__(self, content=b"", status_code=200):
        self.content = content
        self.status_code = status_code
        self.text = content[:500].decode("utf-8", errors="replace")
        self.headers = {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(
                f"HTTP {self.status_code}",
                response=self,
            )


class SiftsXMLSession:
    def __init__(self, responses):
        self.responses = responses
        self.calls = []

    def get(self, url, timeout):
        self.calls.append(url)
        return self.responses.get(
            url,
            SiftsXMLResponse(status_code=404),
        )


def make_sifts_xml_response(records, entry_date="2026-12-06"):
    """Create a compressed XML fixture using the PDBe SIFTS structure."""
    root = ET.Element("entry", {"date": entry_date})
    entity = ET.SubElement(root, "entity", {"entityId": "1"})
    segment = ET.SubElement(entity, "segment", {"segId": "1"})
    listing = ET.SubElement(segment, "listResidue")

    for index, record in enumerate(records, start=1):
        residue = ET.SubElement(
            listing,
            "residue",
            {
                "dbSource": "PDBe",
                "dbCoordSys": "PDBe",
                "dbResNum": str(index),
                "dbResName": record.get("pdb_residue", "ALA"),
            },
        )

        ET.SubElement(
            residue,
            "crossRefDb",
            {
                "dbSource": "PDB",
                "dbCoordSys": "PDBresnum",
                "dbAccessionId": record.get("pdb_id", "1abc"),
                "dbResNum": record["author_residue"],
                "dbResName": record.get("pdb_residue", "ALA"),
                "dbChainId": record.get("chain", "A"),
            },
        )

        for mapping in record.get("uniprot", []):
            ET.SubElement(
                residue,
                "crossRefDb",
                {
                    "dbSource": "UniProt",
                    "dbCoordSys": "UniProt",
                    "dbAccessionId": mapping["accession"],
                    "dbResNum": str(mapping["position"]),
                    "dbResName": mapping.get("residue", "A"),
                },
            )

    xml_bytes = ET.tostring(root, encoding="utf-8")
    return SiftsXMLResponse(gzip.compress(xml_bytes))


def make_sifts_session(
    records,
    pdb_id="1abc",
    source="legacy_xml",
    entry_date="2026-12-06",
):
    """Create a session with controlled remediated/legacy availability."""
    pdb_id = pdb_id.lower()
    base = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts"

    urls = {
        "remediated_xml": (
            f"{base}/xml_remediated/{pdb_id}.xml.gz"
        ),
        "legacy_xml": f"{base}/xml/{pdb_id}.xml.gz",
        "legacy_split_xml": (
            f"{base}/split_xml/{pdb_id[1:3]}/{pdb_id}.xml.gz"
        ),
    }

    if source not in urls:
        raise ValueError(f"Unsupported test XML source: {source}")

    missing = SiftsXMLResponse(status_code=404)
    responses = {url: missing for url in urls.values()}
    responses[urls[source]] = make_sifts_xml_response(
        records,
        entry_date=entry_date,
    )

    return SiftsXMLSession(responses)


class MappingSession:
    def __init__(self):
        self.delegate = make_sifts_session([
            {
                "chain": "A",
                "author_residue": "15",
                "pdb_residue": "ALA",
                "uniprot": [
                    {
                        "accession": "P12345",
                        "position": 105,
                        "residue": "A",
                    }
                ],
            }
        ])

    def get(self, url, timeout):
        return self.delegate.get(url, timeout)


def test_sifts_mapping_converts_author_position_to_uniprot_position():
    assert map_pdb_residue_to_uniprot(
        "1ABC",
        "A",
        15,
        session=MappingSession(),
    ) == ("P12345", 105)


def test_sifts_ambiguous_or_missing_map_is_rejected():
    session = make_sifts_session([])

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC",
            "A",
            15,
            session=session,
        )


class SequenceGetSession:
    """Returns predefined responses or raises predefined exceptions."""

    def __init__(self, outcomes):
        self.outcomes = list(outcomes)
        self.calls = 0

    def get(self, url, timeout, **kwargs):
        self.calls += 1
        outcome = self.outcomes.pop(0)

        if isinstance(outcome, Exception):
            raise outcome

        return outcome


def test_get_retries_http_429_and_then_succeeds(monkeypatch):
    session = SequenceGetSession([
        Response(status_code=429, text="Too many requests"),
        Response(text="success"),
    ])

    delays = []
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: delays.append(delay),
    )

    response = _get_with_retry(
        "https://example.test/resource",
        session,
        max_attempts=3,
    )

    assert response.text == "success"
    assert session.calls == 2
    assert len(delays) == 1


def test_get_retries_nested_slurm_rate_limit_inside_http_400(monkeypatch):
    nested_error = (
        '{"error":"rate_limit_exceeded",'
        '"message":"Maximum 10 requests/second with burst of 20"}'
    )

    session = SequenceGetSession([
        Response(status_code=400, text=nested_error),
        Response(text="success"),
    ])

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: None,
    )

    response = _get_with_retry(
        "https://example.test/ebi",
        session,
        max_attempts=3,
    )

    assert response.text == "success"
    assert session.calls == 2


def test_get_retries_http_503_and_then_succeeds(monkeypatch):
    session = SequenceGetSession([
        Response(status_code=503, text="Service unavailable"),
        Response(text="success"),
    ])

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: None,
    )

    response = _get_with_retry(
        "https://example.test/resource",
        session,
        max_attempts=3,
    )

    assert response.text == "success"
    assert session.calls == 2


def test_get_respects_retry_after_header(monkeypatch):
    session = SequenceGetSession([
        Response(
            status_code=429,
            text="Rate limited",
            headers={"Retry-After": "3"},
        ),
        Response(text="success"),
    ])

    delays = []
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: delays.append(delay),
    )

    response = _get_with_retry(
        "https://example.test/resource",
        session,
        max_attempts=3,
    )

    assert response.text == "success"
    assert delays == [3.0]
    assert session.calls == 2


def test_get_retries_timeout_until_attempt_limit(monkeypatch):
    session = SequenceGetSession([
        requests.Timeout("first timeout"),
        requests.Timeout("second timeout"),
        requests.Timeout("third timeout"),
    ])

    delays = []
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: delays.append(delay),
    )

    with pytest.raises(requests.Timeout):
        _get_with_retry(
            "https://example.test/resource",
            session,
            max_attempts=3,
        )

    assert session.calls == 3
    assert len(delays) == 2


def test_get_does_not_retry_permanent_http_400(monkeypatch):
    session = SequenceGetSession([
        Response(status_code=400, text="Bad request"),
        Response(text="should not be reached"),
    ])

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.time.sleep",
        lambda delay: None,
    )

    with pytest.raises(requests.HTTPError):
        _get_with_retry(
            "https://example.test/resource",
            session,
            max_attempts=3,
        )

    assert session.calls == 1


def test_post_job_submission_is_never_retried():
    class FailedPostSession:
        def __init__(self):
            self.calls = 0

        def post(self, url, data, timeout):
            self.calls += 1
            raise requests.Timeout("Submission timed out")

    session = FailedPostSession()

    with pytest.raises(ConservationError, match="Could not submit"):
        _submit(
            "ncbiblast",
            "test@example.com",
            session,
            program="blastp",
        )

    assert session.calls == 1


def test_blast_job_id_is_preserved_when_blast_polling_fails(monkeypatch):
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.fetch_uniprot_sequence",
        lambda accession, session: (
            "sp|P12345|QUERY",
            "A" * 100,
        ),
    )

    submitted = []

    def fake_submit(tool, email, session, **params):
        submitted.append(tool)
        return "blast-test-job-001"

    def fake_wait(tool, job_id, timeout_s, interval_s, session):
        raise ConservationError("BLAST polling failed")

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._submit",
        fake_submit,
    )
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._wait",
        fake_wait,
    )

    with pytest.raises(ConservationError, match="BLAST polling failed") as exc:
        analyze_conservation(
            "1ABC",
            "A",
            Mutation.parse("A50V"),
            "test@example.com",
            uniprot_accession="P12345",
            uniprot_position=50,
            session=object(),
        )

    assert submitted == ["ncbiblast"]
    assert exc.value.metadata == {
        "blast_job_id": "blast-test-job-001"
    }
    assert "blast-test-job-001" in str(exc.value)


def test_both_job_ids_are_preserved_when_clustal_polling_fails(monkeypatch):
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.fetch_uniprot_sequence",
        lambda accession, session: (
            "sp|P12345|QUERY",
            "A" * 100,
        ),
    )

    submitted = []

    def fake_submit(tool, email, session, **params):
        job_id = (
            "blast-test-job-002"
            if tool == "ncbiblast"
            else "clustal-test-job-002"
        )
        submitted.append((tool, job_id))
        return job_id

    def fake_wait(tool, job_id, timeout_s, interval_s, session):
        if tool == "clustalo":
            raise ConservationError("Clustal polling failed")

    def fake_result(tool, job_id, kind, session):
        assert tool == "ncbiblast"
        assert job_id == "blast-test-job-002"
        assert kind == "accs"
        return "P12345\nP23456\n"

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._submit",
        fake_submit,
    )
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._wait",
        fake_wait,
    )
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._result",
        fake_result,
    )
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation._fetch_homologs",
        lambda accessions, session: (
            ">sp|P12345|QUERY\n"
            + "A" * 100
            + "\n>sp|P23456|HOMOLOG\n"
            + "A" * 100
            + "\n"
        ),
    )

    with pytest.raises(ConservationError, match="Clustal polling failed") as exc:
        analyze_conservation(
            "1ABC",
            "A",
            Mutation.parse("A50V"),
            "test@example.com",
            uniprot_accession="P12345",
            uniprot_position=50,
            session=object(),
        )

    assert submitted == [
        ("ncbiblast", "blast-test-job-002"),
        ("clustalo", "clustal-test-job-002"),
    ]
    assert exc.value.metadata == {
        "blast_job_id": "blast-test-job-002",
        "clustalo_job_id": "clustal-test-job-002",
    }
    assert "blast-test-job-002" in str(exc.value)
    assert "clustal-test-job-002" in str(exc.value)


def test_sifts_mapping_respects_insertion_code_boundaries():
    session = make_sifts_session([
        {
            "chain": "A",
            "author_residue": "10A",
            "uniprot": [
                {"accession": "P12345", "position": 100, "residue": "A"}
            ],
        },
        {
            "chain": "A",
            "author_residue": "15",
            "uniprot": [
                {"accession": "P12345", "position": 105, "residue": "A"}
            ],
        },
    ])

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 10, insertion_code="", session=session
        )

    assert map_pdb_residue_to_uniprot(
        "1ABC", "A", 10, insertion_code="A", session=session
    ) == ("P12345", 100)

    assert map_pdb_residue_to_uniprot(
        "1ABC", "A", 15, insertion_code="", session=session
    ) == ("P12345", 105)

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 15, insertion_code="A", session=session
        )


def test_sifts_mapping_handles_multiple_accessions_and_gaps():
    session = make_sifts_session([
        {
            "author_residue": "5",
            "uniprot": [
                {"accession": "P12345", "position": 105}
            ],
        },
        {
            "author_residue": "25",
            "uniprot": [
                {"accession": "P67890", "position": 206}
            ],
        },
    ])

    assert map_pdb_residue_to_uniprot(
        "1ABC", "A", 5, session=session
    ) == ("P12345", 105)

    assert map_pdb_residue_to_uniprot(
        "1ABC", "A", 25, session=session
    ) == ("P67890", 206)

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 15, session=session
        )


def test_sifts_mapping_rejects_overlapping_accessions():
    session = make_sifts_session([
        {
            "author_residue": "5",
            "uniprot": [
                {"accession": "P12345", "position": 105},
                {"accession": "P67890", "position": 205},
            ],
        },
    ])

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 5, session=session
        )

@pytest.mark.parametrize(
    ("accession", "position"),
    [
        ("P12345", None),
        (None, 50),
    ],
)
def test_analyze_conservation_rejects_partial_uniprot_mapping(
    accession, position
):
    with pytest.raises(ConservationError, match="Supply both"):
        analyze_conservation(
            "1ABC",
            "A",
            Mutation.parse("A50V"),
            "test@example.com",
            uniprot_accession=accession,
            uniprot_position=position,
            session=object(),
        )


def test_explicit_uniprot_mapping_skips_sifts_and_verifies_wild_type(
    monkeypatch,
):
    fetched = {}

    def unexpected_sifts(*args, **kwargs):
        pytest.fail("SIFTS should not run when an explicit mapping is supplied.")

    def fake_fetch(accession, session):
        fetched["accession"] = accession
        sequence = "A" * 49 + "G" + "A" * 50
        return "sp|P12345|QUERY", sequence

    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.map_pdb_residue_to_uniprot",
        unexpected_sifts,
    )
    monkeypatch.setattr(
        "pdb_mutant_impact_visualizer.conservation.fetch_uniprot_sequence",
        fake_fetch,
    )

    with pytest.raises(
        ConservationError,
        match="not mutation wild-type A",
    ):
        analyze_conservation(
            "1ABC",
            "A",
            Mutation.parse("A50V"),
            "test@example.com",
            uniprot_accession=" P12345 ",
            uniprot_position=50,
            session=object(),
        )

    assert fetched["accession"] == "P12345"

def test_sifts_xml_maps_real_style_2aa3_insertion_codes():
    session = make_sifts_session(
        [
            {
                "pdb_id": "2aa3",
                "chain": "D",
                "author_residue": "73A",
                "pdb_residue": "ALA",
                "uniprot": [
                    {"accession": "Q4PRK9", "position": 55, "residue": "A"}
                ],
            },
            {
                "pdb_id": "2aa3",
                "chain": "D",
                "author_residue": "73B",
                "pdb_residue": "TYR",
                "uniprot": [
                    {"accession": "Q4PRK9", "position": 56, "residue": "Y"}
                ],
            },
        ],
        pdb_id="2aa3",
        source="legacy_xml",
    )

    assert map_pdb_residue_to_uniprot(
        "2AA3", "D", 73, insertion_code="A", session=session
    ) == ("Q4PRK9", 55)

    assert map_pdb_residue_to_uniprot(
        "2AA3", "D", 73, insertion_code="B", session=session
    ) == ("Q4PRK9", 56)


def test_sifts_xml_records_exact_mapping_provenance():
    session = make_sifts_session(
        [
            {
                "pdb_id": "2aa3",
                "chain": "D",
                "author_residue": "73A",
                "pdb_residue": "ALA",
                "uniprot": [
                    {"accession": "Q4PRK9", "position": 55, "residue": "A"}
                ],
            },
        ],
        pdb_id="2aa3",
        source="legacy_xml",
        entry_date="2026-12-06",
    )

    mapping = _map_pdb_residue_to_uniprot_details(
        "2AA3",
        "D",
        73,
        insertion_code="A",
        session=session,
    )

    assert mapping["mapping_method"] == "sifts_residue_level_xml"
    assert mapping["mapping_source"] == "legacy_xml"
    assert mapping["sifts_entry_date"] == "2026-12-06"
    assert mapping["pdb_author_residue"] == "73A"
    assert mapping["pdb_residue_name"] == "ALA"
    assert mapping["uniprot_accession"] == "Q4PRK9"
    assert mapping["uniprot_position"] == 55
    assert mapping["uniprot_residue"] == "A"


def test_sifts_xml_prefers_remediated_source():
    session = make_sifts_session(
        [
            {
                "author_residue": "15",
                "uniprot": [
                    {"accession": "P12345", "position": 105}
                ],
            },
        ],
        source="remediated_xml",
    )

    mapping = _map_pdb_residue_to_uniprot_details(
        "1ABC", "A", 15, session=session
    )

    assert mapping["mapping_source"] == "remediated_xml"
    assert len(session.calls) == 1
    assert "/xml_remediated/1abc.xml.gz" in session.calls[0]


def test_sifts_xml_falls_back_to_legacy_source():
    session = make_sifts_session(
        [
            {
                "author_residue": "15",
                "uniprot": [
                    {"accession": "P12345", "position": 105}
                ],
            },
        ],
        source="legacy_xml",
    )

    mapping = _map_pdb_residue_to_uniprot_details(
        "1ABC", "A", 15, session=session
    )

    assert mapping["mapping_source"] == "legacy_xml"
    assert len(session.calls) == 2
    assert "/xml_remediated/1abc.xml.gz" in session.calls[0]
    assert "/xml/1abc.xml.gz" in session.calls[1]


def test_sifts_xml_falls_back_to_split_xml_source():
    session = make_sifts_session(
        [
            {
                "pdb_id": "2aa3",
                "chain": "D",
                "author_residue": "73A",
                "uniprot": [
                    {"accession": "Q4PRK9", "position": 55}
                ],
            },
        ],
        pdb_id="2aa3",
        source="legacy_split_xml",
    )

    mapping = _map_pdb_residue_to_uniprot_details(
        "2AA3", "D", 73, insertion_code="A", session=session
    )

    assert mapping["mapping_source"] == "legacy_split_xml"
    assert len(session.calls) == 3
    assert "/split_xml/aa/2aa3.xml.gz" in session.calls[2]


def test_sifts_xml_does_not_interpolate_across_author_number_gaps():
    session = make_sifts_session([
        {
            "author_residue": "18",
            "uniprot": [
                {"accession": "P12345", "position": 2}
            ],
        },
        {
            "author_residue": "19",
            "uniprot": [
                {"accession": "P12345", "position": 3}
            ],
        },
        {
            "author_residue": "21",
            "uniprot": [
                {"accession": "P12345", "position": 5}
            ],
        },
    ])

    assert map_pdb_residue_to_uniprot(
        "1ABC", "A", 21, session=session
    ) == ("P12345", 5)

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 20, session=session
        )


def test_sifts_xml_rejects_wrong_chain():
    session = make_sifts_session([
        {
            "chain": "B",
            "author_residue": "15",
            "uniprot": [
                {"accession": "P12345", "position": 105}
            ],
        },
    ])

    with pytest.raises(ConservationError, match="exactly one UniProt"):
        map_pdb_residue_to_uniprot(
            "1ABC", "A", 15, session=session
        )
