# SPDX-License-Identifier: GPL-3.0-or-later
"""GPL Stage-1 Alignment Wrapper

Downloads FASTQ files (and the HISAT2 index + optional GTF) from S3,
runs HISAT2 align, optionally runs featureCounts, then uploads the
resulting BAM(s) (and counts.txt if generated) back to S3 under
$HARITICA_GPL_OUTPUT_PREFIX. Writes a `manifest.json` (per-sample
control/treatment grouping) then a `_COMPLETE` marker LAST so stage 2
can wait on the marker without racing the upload.

Input contract
--------------
- HARITICA_GPL_INPUT_KEYS (JSON array): flat list of every FASTQ S3 key
  (all r1 + r2) — used purely for the bulk download.
- HARITICA_GPL_TOOL_PARAMS (JSON object): tool params. When it carries a
  non-empty "samples" list, alignment is driven off that list (the
  writer is the single source of truth for control/treatment grouping):
    {"paired": bool, "strandedness": "0"|"1"|"2"|null, "gtf_key": null,
     "hisat2_index_key": "genomes/{genome_id}/{index_basename}",
     "rna_strandness": "FR"|"RF"|"F"|"R"|"",
     "samples": [ {"sample_id": str, "group": "control"|"treatment"|"sample",
                   "r1_key": "<s3 key>"|null, "r2_key": "<s3 key>"|null,
                   "r1_lane_keys": ["<s3 key>", ...], "r2_lane_keys": [...]}, ...]}
  Each sample's r1_key/r2_key are mapped to its downloaded local file by
  key — one BAM per sample, NO replicate merging. A sample sequenced on
  more than one lane carries its lanes' keys instead (r1_lane_keys /
  r2_lane_keys, in lane order, r1_key/r2_key null): they are joined into
  one file per read here, after download. "sample" is FASTQ-to-BAM's group
  (every card is its own BAM, no control/treatment). When "samples" is
  absent/empty the legacy flat-list stem-inference path is used as a
  back-compat fallback.
  "rna_strandness" is the library's strand as the person set it (the page's
  "Library strandedness"), passed to HISAT2 as --rna-strandness exactly as
  the desktop does (FR / RF for paired reads, F / R single-end; empty or
  anything else: unstranded, no flag). It was never passed, so a stranded
  library aligned differently in the cloud than on the desktop.

Output contract
---------------
- {sample_id}.bam + {sample_id}.bam.bai for every sample.
- manifest.json (JSON array): [{"sample_id", "group", "bam"}, ...] —
  the stage-2 consumer assigns BAMs to control/treatment by `group`,
  never by sort order. Each entry also says what aligned it, for the run's
  Methods: "aligner" ("hisat2"), "aligner_version" (from `hisat2 --version`,
  null when it can't be read), "index" (the index prefix's folder and name),
  "paired", and "rna_strandness" (the --rna-strandness value passed, "" for
  none).
- _progress.json — the stage's progress while it runs: {"phase": "running",
  "units": {"done", "total", "noun": "samples"}, "heartbeat_at": <Unix
  seconds>}, written at the start and then every 10 s (never more often)
  until just before the marker, so the app can show "2 of 4 samples" and
  that the stage is alive. Stage 2 never reads it.
- _COMPLETE marker — written LAST, after the manifest.

License: GPL-3.0-or-later (this wrapper aggregates GPL-3 binaries —
HISAT2, subread/featureCounts — plus the SciPy stack). The wrapper
itself is GPL-3 to satisfy the FSF "mere aggregation" boundary with
the closed-source main image (`haritica-{env}-api`), which talks to
this image only via S3.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Dict, Iterable, List
from urllib.parse import urlparse

import boto3


def _env(name: str, default: str | None = None, *, required: bool = False) -> str:
    val = os.environ.get(name, default)
    if required and not val:
        print(f"[run_alignment] ERROR: required env var {name} is not set")
        sys.exit(2)
    return val or ""


def _parse_s3_uri(uri: str) -> tuple[str, str]:
    """Return (bucket, key_prefix) from a full s3:// URI."""
    parsed = urlparse(uri)
    if parsed.scheme != "s3" or not parsed.netloc:
        raise ValueError(f"not an s3:// URI: {uri!r}")
    return parsed.netloc, parsed.path.lstrip("/")


def _run(cmd: List[str], *, cwd: Path | None = None) -> None:
    print(f"[run_alignment] $ {shlex.join(cmd)}")
    subprocess.run(cmd, check=True, cwd=cwd)


def _download_keys(s3, bucket: str, keys: Iterable[str], dest: Path) -> Dict[str, Path]:
    """Each key to a local file of its own, by key. Keys were saved as ``dest/<file name>`` and
    found again by file name, so two samples' ``runA/R1.fastq.gz`` and ``runB/R1.fastq.gz``
    became one file and both samples were aligned from it (a443's (8) sibling, 2026-12-14). The
    first keeps ``dest/<name>``; another key of that name goes to ``dest/<n>/<name>``; one key
    listed twice is one file."""
    local_of: Dict[str, Path] = {}
    taken = set()
    for key in keys:
        if not key or key in local_of:
            continue
        name = Path(key).name
        local, n = dest / name, 1
        while local in taken:
            n += 1
            local = dest / str(n) / name
        local.parent.mkdir(parents=True, exist_ok=True)
        print(f"[run_alignment] downloading s3://{bucket}/{key} -> {local}")
        s3.download_file(bucket, key, str(local))
        taken.add(local)
        local_of[key] = local
    return local_of


#: The groups a sample may name: DE and the others' two, and FASTQ-to-BAM's one (each card its
#: own BAM; its writer said "sample", which this runner refused: every cloud FASTQ-to-BAM job
#: stopped here, PLAT's finding 4, 2026-12-14).
GROUPS = ("control", "treatment", "sample")


def _join_lanes(lanes: List[Path], dest: Path, drop: Iterable[Path] = ()) -> Path:
    """One FASTQ of a sample's lanes of one read, in the order given (the writer's lane order):
    gzip members join as they are, as plain text does. Lanes mixing the two can't be joined byte
    for byte and are refused (exit 2). Each lane in `drop` is removed once copied (the GPL stage's
    disk holds the inputs once). PLAT's lane finding, 2026-12-14: lanes were joined at submit,
    where a key is no file."""
    gz = []
    for lane in lanes:
        with open(lane, "rb") as head:
            gz.append(head.read(2) == b"\x1f\x8b")
    if len(set(gz)) > 1:
        print(
            f"[run_alignment] ERROR: the lanes {[lane.name for lane in lanes]} mix gzipped and "
            "plain FASTQ; they can't be joined into one file"
        )
        sys.exit(2)
    out = dest.with_name(dest.name + (".fastq.gz" if gz[0] else ".fastq"))
    out.parent.mkdir(parents=True, exist_ok=True)
    dropped = set(drop)
    with open(out, "wb") as joined:
        for lane in lanes:
            with open(lane, "rb") as src:
                shutil.copyfileobj(src, joined, 1 << 20)
            if lane in dropped:
                lane.unlink(missing_ok=True)
    print(f"[run_alignment] joined {len(lanes)} lanes -> {out.name}")
    return out


def _upload_dir(s3, dest_bucket: str, dest_prefix: str, source: Path) -> List[str]:
    """Upload every regular file under `source` to s3://dest_bucket/dest_prefix.
    Returns the list of uploaded keys (without the bucket portion)."""
    uploaded: List[str] = []
    for path in sorted(source.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(source).as_posix()
        key = f"{dest_prefix.rstrip('/')}/{rel}"
        print(f"[run_alignment] uploading {path} -> s3://{dest_bucket}/{key}")
        s3.upload_file(str(path), dest_bucket, key)
        uploaded.append(key)
    return uploaded


#: The stage's progress, beside its outputs (see "Output contract").
STATUS_NAME = "_progress.json"
STATUS_INTERVAL_S = 10.0
#: The status file's own S3 client gives up fast and never retries (a missed write is harmless:
#: the next comes STATUS_INTERVAL_S later), so one write takes at most about
#: STATUS_CONNECT_TIMEOUT_S + STATUS_READ_TIMEOUT_S, and stop() (which waits STATUS_STOP_WAIT_S)
#: always returns after the last write: the _COMPLETE marker stays the last S3 write.
STATUS_CONNECT_TIMEOUT_S = 2
STATUS_READ_TIMEOUT_S = 3
STATUS_STOP_WAIT_S = 15.0


def _status_client():
    """The status file's S3 client: short timeouts, no retries (see STATUS_STOP_WAIT_S)."""
    from botocore.config import Config

    return boto3.client(
        "s3",
        config=Config(
            connect_timeout=STATUS_CONNECT_TIMEOUT_S,
            read_timeout=STATUS_READ_TIMEOUT_S,
            retries={"max_attempts": 1, "mode": "standard"},
        ),
    )


class _Status:
    """Samples aligned so far, written to {out_prefix}/_progress.json at the start and then
    every STATUS_INTERVAL_S from a thread (at most one write per interval), so the app can count
    them and see the stage is alive. A failed write is logged once and never stops the run.
    Without a client (``s3`` None) it writes nothing: a no-op writer."""

    def __init__(self, s3, bucket: str, prefix: str, total: int):
        self._s3 = s3
        self._bucket = bucket
        self._key = f"{prefix.rstrip('/')}/{STATUS_NAME}"
        self._total = max(0, int(total))
        self._done = 0
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._warned = False
        self._thread = threading.Thread(target=self._loop, name="status", daemon=True)

    def start(self) -> None:
        if self._s3 is None:
            return
        self._write()
        self._thread.start()

    def sample_done(self) -> None:
        with self._lock:
            self._done = min(self._total, self._done + 1)

    def stop(self) -> None:
        """No write after this returns: the thread ends, and a write in flight is bounded by the
        status client's timeouts, well inside STATUS_STOP_WAIT_S."""
        self._stop.set()
        if self._thread.is_alive():
            self._thread.join(timeout=STATUS_STOP_WAIT_S)

    def _loop(self) -> None:
        while not self._stop.wait(STATUS_INTERVAL_S):
            self._write()

    def _write(self) -> None:
        if self._total <= 0:
            return
        with self._lock:
            done = self._done
        body = {
            "phase": "running",
            "units": {"done": done, "total": self._total, "noun": "samples"},
            "heartbeat_at": round(time.time(), 3),
        }
        try:
            self._s3.put_object(
                Bucket=self._bucket, Key=self._key, Body=json.dumps(body).encode("utf-8")
            )
        except Exception as e:  # noqa: BLE001 - progress never stops the alignment
            if not self._warned:
                self._warned = True
                print(f"[run_alignment] WARN: status write failed: {e}", flush=True)


def _start_status(bucket: str, prefix: str, total: int) -> _Status:
    """The stage's status writer, started. If its S3 client can't be made, it is logged once and
    a no-op writer is used: the progress file never stops the alignment."""
    try:
        s3 = _status_client()
    except Exception as e:  # noqa: BLE001 - progress never stops the alignment
        print(f"[run_alignment] WARN: no status file (its S3 client failed: {e})", flush=True)
        s3 = None
    status = _Status(s3, bucket, prefix, total)
    status.start()
    return status


def _strandness_args(rna_strandness: str, paired: bool) -> List[str]:
    """HISAT2's --rna-strandness for the library's strand, the same value the
    desktop passes: FR / RF for paired reads, F / R for single-end ones
    (HISAT2's manual). One "Library strandedness" setting (FR / RF) serves
    both layouts: a single-end run takes its first letter, a paired run given
    F / R takes FR / RF. Empty or anything else: unstranded, no flag."""
    key = (rna_strandness or "").strip().upper()
    if key not in ("FR", "RF", "F", "R"):
        return []
    return ["--rna-strandness", {"F": "FR", "R": "RF"}.get(key, key) if paired else key[0]]


def _hisat2_version() -> str | None:
    """HISAT2's version number from `hisat2 --version` ("2.2.1"), or None when
    it can't be read: the Methods never guess one."""
    try:
        out = subprocess.run(
            ["hisat2", "--version"], capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.SubprocessError):
        return None
    match = re.search(r"version\s+(\S+)", (out.stdout or "") + (out.stderr or ""))
    return match.group(1) if match else None


def _index_name(index_key: str, index_prefix: str) -> str:
    """The index as the Methods name it: a catalog genome's id with its prefix
    ("GRCz12/genome"; the id alone when they're the same), else the prefix of
    the person's own index."""
    base = Path(index_prefix).name
    parts = [p for p in (index_key or "").split("/") if p]
    if len(parts) >= 2 and parts[0] == "genomes":
        return parts[1] if parts[1] == base else f"{parts[1]}/{base}"
    return base


def _align_one(
    index_prefix: str,
    sample: str,
    r1: Path,
    r2: Path | None,
    out_dir: Path,
    rna_strandness: str = "",
) -> Path:
    """Align a single sample (paired if r2 is given, else single-end) with
    HISAT2, sort + index, and return the {sample}.bam path. samtools index
    produces the sibling {sample}.bam.bai. ``rna_strandness``: the library's
    strand (see _strandness_args)."""
    sam = out_dir / f"{sample}.sam"
    bam = out_dir / f"{sample}.bam"
    hisat2_cmd = ["hisat2", "-x", index_prefix]
    if r2 is not None:
        hisat2_cmd += ["-1", str(r1), "-2", str(r2)]
    else:
        hisat2_cmd += ["-U", str(r1)]
    hisat2_cmd += _strandness_args(rna_strandness, paired=r2 is not None)
    hisat2_cmd += ["-S", str(sam), "-p", "8"]
    _run(hisat2_cmd)
    # CLOUD-GPL-SAMTOOLS-SORT-CLEANUP-0001: pin samtools' temp prefix to the
    # NVMe scratch dir, and cap per-thread memory. The default temp prefix
    # points at /tmp (small container overlay FS), which fills under
    # concurrent jobs and triggers a bare "exit 1" on the second sample —
    # blocking every multi-sample FASTQ+HISAT2 cloud submit across
    # DE/WGCNA/Enrichment/GSEA/MMAPPR/Variant-Annotation that lands on a
    # shared Batch node. -m 1G keeps the 8-thread peak under 8 GB so the
    # NVMe headroom stays comfortable; -T puts both the sort output and
    # the spill files on the same volume. Cleanup is unchanged (the SAM is
    # unlinked after the index step).
    sort_tmp_prefix = str(out_dir / f"{sample}.sort.tmp")
    _run([
        "samtools", "sort",
        "-@", "8",
        "-m", "1G",
        "-T", sort_tmp_prefix,
        "-o", str(bam),
        str(sam),
    ])
    _run(["samtools", "index", str(bam)])
    sam.unlink(missing_ok=True)
    return bam


def _install_scoped_session() -> None:
    """Re-assume the inner BatchJobBaseRole with the haritica-user-id session
    tag so per-user-tag-conditioned S3 reads work.

    The Batch container starts running as the OUTER BatchJobBaseRole, whose
    inline policy grants ONLY `sts:AssumeRole` + `sts:TagSession` on the inner
    `haritica-{env}-batch-job-base` role — it has no direct S3 permissions.
    The inner role holds the actual S3 grants, scoped by the haritica-user-id
    session tag (per-user prefix isolation in S3 bucket policies). Without this
    assume-role-with-tag dance, every S3 call from inside the GPL stage fails
    with 403 Forbidden.

    Mirrors what the closed-source main worker's
    server/aws_creds.install_scoped_default_session() does — inline here so
    this GPL-3 wrapper doesn't import any closed-source code (the
    closed-source / GPL-3 isolation boundary is via S3, not Python imports).

    Required env vars (all set by server/batch_submitter._plan_pipeline at
    submission time):
      BATCH_JOB_BASE_ROLE_ARN — the inner role to assume (has S3 perms)
      HARITICA_USER_ID        — the haritica-user-id session tag value
      HARITICA_JOB_ID         — used to build a unique RoleSessionName

    No-op when those env vars are unset (e.g. local debugging) — the default
    credential chain handles that case.
    """
    role_arn = os.environ.get("BATCH_JOB_BASE_ROLE_ARN", "")
    user_id = os.environ.get("HARITICA_USER_ID", "")
    job_id = os.environ.get("HARITICA_JOB_ID", "unknown")
    if not (role_arn and user_id):
        print(
            "[run_alignment] BATCH_JOB_BASE_ROLE_ARN or HARITICA_USER_ID "
            "unset — using default credential chain",
            flush=True,
        )
        return

    import botocore.session
    from botocore.credentials import RefreshableCredentials

    session_name = f"haritica-job-{job_id[:32]}"

    def _refresh() -> dict:
        # Bare boto3 client here, NOT the default session — avoids infinite
        # recursion if anything in the default session ever calls back into us
        # during refresh.
        sts = boto3.Session().client("sts")
        resp = sts.assume_role(
            RoleArn=role_arn,
            RoleSessionName=session_name,
            Tags=[{"Key": "haritica-user-id", "Value": user_id}],
            DurationSeconds=3600,  # role-chaining cap; refresh handles the rest
        )
        c = resp["Credentials"]
        return {
            "access_key": c["AccessKeyId"],
            "secret_key": c["SecretAccessKey"],
            "token": c["SessionToken"],
            "expiry_time": c["Expiration"].isoformat(),
        }

    creds = RefreshableCredentials.create_from_metadata(
        metadata=_refresh(),
        refresh_using=_refresh,
        method="sts-assume-role",
    )
    botocore_session = botocore.session.get_session()
    botocore_session._credentials = creds
    boto3.DEFAULT_SESSION = boto3.Session(botocore_session=botocore_session)
    print(
        f"[run_alignment] installed scoped credentials "
        f"(user={user_id[:8]}..., session={session_name})",
        flush=True,
    )


def main() -> int:
    _install_scoped_session()
    input_bucket = _env("S3_INPUT_BUCKET", required=True)
    references_bucket = _env("S3_REFERENCES_BUCKET")
    results_bucket = _env("S3_RESULTS_BUCKET", required=True)
    output_prefix_uri = _env("HARITICA_GPL_OUTPUT_PREFIX", required=True)
    input_keys = json.loads(_env("HARITICA_GPL_INPUT_KEYS", "[]"))
    tool_params = json.loads(_env("HARITICA_GPL_TOOL_PARAMS", "{}"))

    out_bucket, out_prefix = _parse_s3_uri(output_prefix_uri)
    if out_bucket != results_bucket:
        # Allow it but log the mismatch — in practice the output prefix is
        # always under S3_RESULTS_BUCKET (see batch_submitter._plan_pipeline).
        print(
            f"[run_alignment] note: output bucket '{out_bucket}' != "
            f"S3_RESULTS_BUCKET '{results_bucket}'"
        )

    work = Path(_env("HARITICA_WORK_DIR", "/mnt/nvme"))
    work.mkdir(parents=True, exist_ok=True)
    fastq_dir = work / "fastq"
    fastq_dir.mkdir(exist_ok=True)
    out_dir = work / "out"
    out_dir.mkdir(exist_ok=True)

    s3 = boto3.client("s3")

    # ----- Progress: samples aligned, every 10 s (_progress.json) -----
    _n_samples = len(tool_params.get("samples") or []) or (
        len([k for k in input_keys if k]) // (2 if tool_params.get("paired") else 1)
    )
    status = _start_status(out_bucket, out_prefix, _n_samples)

    # ----- Download FASTQ files -----
    local_of = _download_keys(s3, input_bucket, input_keys, fastq_dir)
    fastq_paths = [local_of[k] for k in input_keys if k]
    if not fastq_paths:
        print("[run_alignment] ERROR: no FASTQ files to align")
        return 2

    # ----- Resolve HISAT2 index -----
    index_key = tool_params.get("hisat2_index_key") or ""
    index_keys = tool_params.get("hisat2_index_keys") or []
    index_prefix: str | None = None
    idx_dir = work / "hisat2_index"

    # Case A: explicit per-file keys for a CUSTOM user-uploaded index. Each
    # .N.ht2 was uploaded under its own uploads/{uid}/{uuid}/ prefix (no shared
    # directory), so we can't prefix-list them — download exactly the given keys
    # from the INPUT bucket (the worker's session role already reads
    # uploads/{user_id}/ for the FASTQ download). Then derive the basename.
    if index_keys:
        idx_dir.mkdir(exist_ok=True)
        for k in index_keys:
            if not (k.endswith(".ht2") or k.endswith(".ht2l")):
                continue
            local = idx_dir / Path(k).name
            print(f"[run_alignment] downloading custom index s3://{input_bucket}/{k} -> {local}")
            s3.download_file(input_bucket, k, str(local))
        sample = next(idx_dir.glob("*.ht2"), None) or next(idx_dir.glob("*.ht2l"), None)
        if sample:
            base = sample.name
            if ".ht2" in base:
                base = base.rsplit(".", 2)[0]
            index_prefix = str(idx_dir / base)
        else:
            print("[run_alignment] WARN: no .ht2 files among hisat2_index_keys")

    # Case B: a bundled catalog genome (or a co-located custom prefix). Pick the
    # bucket by key prefix: uploads/ -> INPUT bucket; genomes/ -> REFERENCES.
    _index_is_upload = index_key.startswith("uploads/")
    index_bucket = input_bucket if _index_is_upload else references_bucket
    if index_prefix is None and index_key and index_bucket:
        # Index is a set of .ht2 files sharing a basename. The key may point at
        # the basename (e.g. "indexes/grcz11/genome") or any one .ht2 file.
        idx_dir = work / "hisat2_index"
        idx_dir.mkdir(exist_ok=True)
        # List all keys under the index prefix
        list_prefix = index_key.rsplit("/", 1)[0] if "/" in index_key else index_key
        # Pull every sibling .ht2 file
        paginator = s3.get_paginator("list_objects_v2")
        downloaded_any = False
        for page in paginator.paginate(Bucket=index_bucket, Prefix=list_prefix):
            for entry in page.get("Contents", []) or []:
                k = entry["Key"]
                if not (k.endswith(".ht2") or k.endswith(".ht2l")):
                    continue
                local = idx_dir / Path(k).name
                print(f"[run_alignment] downloading index s3://{index_bucket}/{k} -> {local}")
                s3.download_file(index_bucket, k, str(local))
                downloaded_any = True
        if downloaded_any:
            # Strip any .#.ht2 suffix to find the basename
            sample = next(idx_dir.glob("*.ht2"), None) or next(idx_dir.glob("*.ht2l"), None)
            if sample:
                base = sample.name
                # e.g. "genome.1.ht2" -> "genome"
                if ".ht2" in base:
                    base = base.rsplit(".", 2)[0]
                index_prefix = str(idx_dir / base)
        else:
            print(f"[run_alignment] WARN: no .ht2 files found under s3://{index_bucket}/{list_prefix}")
    if not index_prefix:
        print("[run_alignment] ERROR: HISAT2 index could not be resolved (set tool_params.hisat2_index_key + S3_REFERENCES_BUCKET)")
        return 2

    # ----- Run HISAT2 -----
    # `bam_paths` feeds the optional featureCounts call; `manifest_entries`
    # records the control/treatment grouping for the stage-2 consumer.
    paired = bool(tool_params.get("paired", False))
    rna_strandness = str(tool_params.get("rna_strandness") or "")
    bam_paths: List[Path] = []
    # What aligned each sample, said in its manifest entry for the run's Methods.
    aligned_by = {"aligner": "hisat2", "aligner_version": _hisat2_version()}

    def _said(r2: Path | None) -> dict:
        args = _strandness_args(rna_strandness, paired=r2 is not None)
        return {
            **aligned_by,
            "index": _index_name(index_key, index_prefix),
            "paired": r2 is not None,
            "rna_strandness": args[1] if args else "",
        }
    manifest_entries: List[dict] = []

    samples = tool_params.get("samples") or []
    if samples:
        # ---- Preferred path: explicit `samples` array from the writer ----
        # The writer is the single source of truth for control/treatment.
        # Map each sample's r1_key/r2_key onto its downloaded local file by
        # key (never by file name: two samples' R1.fastq.gz are two files). One
        # BAM per sample, NO replicate merging.
        def _resolve(key: str | None) -> Path | None:
            if not key:
                return None
            local = local_of.get(key)
            if local is None:
                # A wrong split = silently inverted DE results — fail loud.
                print(
                    f"[run_alignment] ERROR: FASTQ key {key!r} was not among the downloaded "
                    f"inputs {sorted(local_of)}"
                )
                sys.exit(2)
            return local

        # A lane's download is removed once joined unless its key is named anywhere else too.
        named: Dict[str, int] = {}
        for entry in samples:
            for mate in ("r1", "r2"):
                for key in [entry.get(f"{mate}_key"), *(entry.get(f"{mate}_lane_keys") or [])]:
                    if key:
                        named[key] = named.get(key, 0) + 1

        def _reads_of(entry: dict, mate: str, sample_id: str, index: int) -> Path | None:
            """The sample's file of one read: its key's download, or its lanes' downloads joined
            (in a folder of the sample's own, by its place in the list: two ids that read alike
            once made safe never share a file)."""
            lane_keys = entry.get(f"{mate}_lane_keys") or []
            if not lane_keys:
                return _resolve(entry.get(f"{mate}_key"))
            lanes = [_resolve(key) for key in lane_keys]
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", sample_id)
            return _join_lanes(
                lanes,
                work / "lanes" / str(index) / f"{safe}_{mate.upper()}",
                drop=[lane for key, lane in zip(lane_keys, lanes) if named.get(key) == 1],
            )

        seen_ids: set[str] = set()
        for index, entry in enumerate(samples):
            sample_id = str(entry.get("sample_id") or "").strip()
            group = str(entry.get("group") or "").strip()
            if not sample_id:
                print(f"[run_alignment] ERROR: sample entry missing sample_id: {entry!r}")
                return 2
            if sample_id in seen_ids:
                print(f"[run_alignment] ERROR: duplicate sample_id {sample_id!r}")
                return 2
            seen_ids.add(sample_id)
            if group not in GROUPS:
                print(
                    f"[run_alignment] ERROR: sample {sample_id!r} has invalid group "
                    f"{group!r} (expected one of {', '.join(GROUPS)})"
                )
                return 2
            r1 = _reads_of(entry, "r1", sample_id, index)
            if r1 is None:
                print(f"[run_alignment] ERROR: sample {sample_id!r} has no r1_key")
                return 2
            # Single-end when r2_key / r2_lane_keys are null/absent; paired otherwise.
            r2 = _reads_of(entry, "r2", sample_id, index)
            print(
                f"[run_alignment] aligning sample={sample_id} group={group} "
                f"r1={r1.name}" + (f" r2={r2.name}" if r2 else " (single-end)")
            )
            bam = _align_one(
                index_prefix, sample_id, r1, r2, out_dir, rna_strandness=rna_strandness
            )
            bam_paths.append(bam)
            manifest_entries.append(
                {"sample_id": sample_id, "group": group, "bam": bam.name, **_said(r2)}
            )
            status.sample_done()
    elif paired:
        # ---- Back-compat fallback: flat list, pair adjacent files ----
        # [r1_a, r2_a, r1_b, r2_b, ...] — used only when `samples` is absent.
        if len(fastq_paths) % 2 != 0:
            print("[run_alignment] ERROR: paired=true but odd number of FASTQ inputs")
            return 2
        pairs = list(zip(fastq_paths[0::2], fastq_paths[1::2]))
        for r1, r2 in pairs:
            sample = r1.stem.replace(".fastq", "").replace(".fq", "")
            bam = _align_one(
                index_prefix, sample, r1, r2, out_dir, rna_strandness=rna_strandness
            )
            bam_paths.append(bam)
            manifest_entries.append(
                {"sample_id": sample, "group": "", "bam": bam.name, **_said(r2)}
            )
            status.sample_done()
    else:
        # ---- Back-compat fallback: flat list, single-end ----
        for r1 in fastq_paths:
            sample = r1.stem.replace(".fastq", "").replace(".fq", "")
            bam = _align_one(
                index_prefix, sample, r1, None, out_dir, rna_strandness=rna_strandness
            )
            bam_paths.append(bam)
            manifest_entries.append(
                {"sample_id": sample, "group": "", "bam": bam.name, **_said(None)}
            )
            status.sample_done()

    # ----- Optional featureCounts -----
    gtf_key = tool_params.get("gtf_key")
    if gtf_key and references_bucket:
        gtf_local = work / Path(gtf_key).name
        print(f"[run_alignment] downloading GTF s3://{references_bucket}/{gtf_key} -> {gtf_local}")
        s3.download_file(references_bucket, gtf_key, str(gtf_local))

        counts_path = out_dir / "counts.txt"
        strandedness = str(tool_params.get("strandedness") or "0")
        fc_cmd = [
            "featureCounts",
            "-T", "8",
            "-s", strandedness,
            "-a", str(gtf_local),
            "-o", str(counts_path),
        ]
        if paired:
            fc_cmd.append("-p")
        fc_cmd.extend(str(b) for b in bam_paths)
        _run(fc_cmd)

    # ----- Write manifest.json (BEFORE upload, so _upload_dir ships it) -----
    # The stage-2 consumer reads this to assign BAMs to control/treatment by
    # `group` — never by sort order. Lands at {out_prefix}/manifest.json.
    manifest_local = out_dir / "manifest.json"
    with open(manifest_local, "w") as f:
        json.dump(manifest_entries, f, indent=2)
    print(f"[run_alignment] wrote manifest.json with {len(manifest_entries)} sample(s)")

    # ----- Upload outputs (BAMs, .bam.bai, manifest.json) -----
    uploaded = _upload_dir(s3, out_bucket, out_prefix, out_dir)
    print(f"[run_alignment] uploaded {len(uploaded)} output objects under s3://{out_bucket}/{out_prefix}")

    # ----- Write _COMPLETE marker LAST (the very last S3 write) -----
    status.stop()
    marker_key = f"{out_prefix.rstrip('/')}/_COMPLETE"
    s3.put_object(Bucket=out_bucket, Key=marker_key, Body=b"")
    print(f"[run_alignment] wrote completion marker s3://{out_bucket}/{marker_key}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
