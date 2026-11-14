"""Streaming BAM alignment parsing shared by the main and lineage workflows."""

from __future__ import annotations

import re
from functools import lru_cache
import subprocess
import tempfile
from pathlib import Path
from typing import AbstractSet, Any, Dict, List, Mapping, Tuple


CIGAR_RE = re.compile(r"([0-9]+)([MIDNSHP=X])")
UNMAPPED = 0x4
REVERSE = 0x10
FIRST_MATE = 0x40
SECOND_MATE = 0x80


def normalize_read_id(query_id: str) -> str:
    name = query_id.strip().split()[0]
    if name.startswith(("R1::", "R2::")):
        name = name[4:]
    return name[:-2] if name.endswith(("/1", "/2")) else name


def mate_from_sam(query_id: str, flag: int) -> str:
    if flag & FIRST_MATE:
        return "R1"
    if flag & SECOND_MATE:
        return "R2"
    if query_id.endswith("/1"):
        return "R1"
    if query_id.endswith("/2"):
        return "R2"
    return "unknown"


@lru_cache(maxsize=65536)
def cigar_metrics(cigar: str) -> Tuple[int, int, int]:
    """Return query length, aligned query span, and alignment block length."""
    if not cigar or cigar == "*":
        return 0, 0, 0

    query_len = 0
    query_aligned = 0
    aln_len = 0
    parsed_to = 0
    for match in CIGAR_RE.finditer(cigar):
        if match.start() != parsed_to:
            raise ValueError(f"Invalid CIGAR: {cigar}")
        length = int(match.group(1))
        op = match.group(2)
        parsed_to = match.end()
        if op in "MIS=XH":
            query_len += length
        if op in "MI=X":
            query_aligned += length
        if op in "MIDN=X":
            aln_len += length
    if parsed_to != len(cigar):
        raise ValueError(f"Invalid CIGAR: {cigar}")
    return query_len, query_aligned, aln_len


def sam_int_tag(optional_fields: List[str], tag: str) -> int | None:
    prefix = f"{tag}:i:"
    for field in optional_fields:
        if field.startswith(prefix):
            return int(field[len(prefix):])
    return None


def alignment_is_better(candidate: Mapping[str, Any], current: Mapping[str, Any] | None) -> bool:
    if current is None:
        return True
    for field in ("identity", "aln_len", "matches", "mapq", "qcov", "target_len"):
        if candidate[field] > current[field]:
            return True
        if candidate[field] < current[field]:
            return False
    return str(candidate["target_id"]) < str(current["target_id"])


def _parse_sq_header(line: str, reference_lengths: Dict[str, int]) -> None:
    values: Dict[str, str] = {}
    for field in line.rstrip("\r\n").split("\t")[1:]:
        key, sep, value = field.partition(":")
        if sep:
            values[key] = value
    if values.get("SN") and values.get("LN"):
        reference_lengths[values["SN"]] = int(values["LN"])


def read_bam_best_hits(
    bam_path: str | Path,
    marker: str,
    valid_targets: AbstractSet[str] | Mapping[str, Mapping[str, str]],
    min_identity: float,
    min_aln_len: int,
    min_qcov: float,
    min_mapq: int,
    samtools_path: str = "samtools",
) -> Tuple[List[Dict[str, Any]], Dict[str, int]]:
    """Stream a BAM through samtools and retain only one best hit per mate."""
    path = Path(bam_path)
    if not path.exists() or path.stat().st_size == 0:
        return [], {"total_alignments": 0, "passed_alignments": 0}

    reference_lengths: Dict[str, int] = {}
    best: Dict[Tuple[str, str], Dict[str, Any]] = {}
    total_alignments = 0
    passed_alignments = 0
    cmd = [samtools_path, "view", "-h", str(path)]

    with tempfile.TemporaryFile(mode="w+t", encoding="utf-8") as stderr:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=stderr, text=True)
        if proc.stdout is None:
            proc.terminate()
            raise RuntimeError(f"Could not read samtools output for BAM: {path}")
        try:
            for line_no, line in enumerate(proc.stdout, start=1):
                if line.startswith("@SQ\t"):
                    _parse_sq_header(line, reference_lengths)
                    continue
                if line.startswith("@"):
                    continue

                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 11:
                    continue
                total_alignments += 1
                try:
                    query_id = fields[0]
                    flag = int(fields[1])
                    target_id = fields[2]
                    mapq = int(fields[4])
                    cigar = fields[5]
                except ValueError as exc:
                    raise ValueError(f"Invalid SAM record from {path} at output line {line_no}") from exc

                if flag & UNMAPPED or target_id == "*":
                    continue
                if isinstance(valid_targets, Mapping):
                    tax = valid_targets.get(target_id)
                    if not tax or tax.get("marker") != marker:
                        continue
                elif target_id not in valid_targets:
                    continue

                query_len, query_aligned, aln_len = cigar_metrics(cigar)
                if query_len <= 0 or aln_len <= 0:
                    continue
                nm = sam_int_tag(fields[11:], "NM")
                if nm is None:
                    raise ValueError(f"SAM record lacks NM:i tag in {path} at output line {line_no}: {query_id}")

                matches = max(0, aln_len - nm)
                identity = matches / float(aln_len)
                qcov = query_aligned / float(query_len)
                if identity < min_identity or aln_len < min_aln_len or qcov < min_qcov or mapq < min_mapq:
                    continue

                mate = mate_from_sam(query_id, flag)
                if mate == "unknown":
                    raise ValueError(
                        f"BAM query lacks /1,/2 suffix and first/second-mate flag in {path} "
                        f"at output line {line_no}: {query_id}"
                    )
                pair_id = normalize_read_id(query_id)
                target_len = reference_lengths.get(target_id)
                if target_len is None:
                    raise ValueError(f"BAM header lacks @SQ length for target {target_id}: {path}")

                hit: Dict[str, Any] = {
                    "query_id": query_id,
                    "pair_id": pair_id,
                    "mate": mate,
                    "strand": "-" if flag & REVERSE else "+",
                    "target_id": target_id,
                    "target_len": target_len,
                    "matches": matches,
                    "aln_len": aln_len,
                    "mapq": mapq,
                    "identity": identity,
                    "qcov": qcov,
                }
                passed_alignments += 1
                key = (pair_id, mate)
                if alignment_is_better(hit, best.get(key)):
                    best[key] = hit
        except BaseException:
            proc.stdout.close()
            proc.terminate()
            proc.wait()
            raise
        finally:
            if not proc.stdout.closed:
                proc.stdout.close()

        returncode = proc.wait()
        if returncode != 0:
            stderr.seek(0)
            detail = stderr.read().strip()
            message = f"samtools view failed for BAM: {path}; returncode={returncode}"
            if detail:
                message += f"\n{detail}"
            raise RuntimeError(message)

    ordered = [best[key] for key in sorted(best)]
    return ordered, {"total_alignments": total_alignments, "passed_alignments": passed_alignments}
