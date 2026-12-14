"""Unified CLI entrypoint for Carrier Scan (`python3 -m carrier` or `carryscan`)."""
import runpy
import shutil
import subprocess
import sys

from carrier import paths as CP

USAGE = """\
usage: carryscan <command> [args...]

Commands:
  doctor      Check required tools, reference tables, and detected inputs
  setup       Download public reference data and build Stage 1 (bin/setup.sh)
  scan        Run full gVCF scan: Stages 1 -> 2 -> 3 -> report (bin/run_scan.sh)
  readstage   Run Stage 4 FASTQ bait-and-align (bin/run_readstage.sh)
  spliceai    Score class-4u splice variants locally (bin/run_spliceai.sh)
  report      Regenerate report, CSVs, clinic request, and share-safe QC
  digest      Generate pseudonymized ID-only digest + local key
  readcheck   Run gVCF orientation/strand/low-AF read QC on digest findings
  partner     Generate partner template or compute joint offspring risk
  paralogs    Run alignment-free FASTQ paralog callers (`cn` or `cyp21a2`)
  panel       Run optional CPIC MT-RNR1 + FUT2 gVCF panel
  test        Run unit, property-based, synthetic, and table test suites
"""

_PY_COMMANDS = {
    "report": "carrier.report",
    "digest": "carrier.digest",
    "readcheck": "carrier.readcheck",
    "partner": "carrier.partner_match",
    "panel": "carrier.panels.mtrnr1_fut2",
}

_SH_COMMANDS = {
    "setup": "setup.sh",
    "scan": "run_scan.sh",
    "readstage": "run_readstage.sh",
    "spliceai": "run_spliceai.sh",
}


def _tool_version(name):
    path = shutil.which(name)
    if not path:
        for cand in (f"/opt/homebrew/bin/{name}", f"/usr/local/bin/{name}"):
            if shutil.which(cand):
                path = cand
                break
    if not path:
        return None
    flag = "--version" if name != "cc" else "--version"
    try:
        out = subprocess.run([path, flag], capture_output=True, text=True, errors="replace", timeout=5)
        line = (out.stdout or out.stderr).splitlines()
        return line[0].strip() if line else "present"
    except (OSError, subprocess.SubprocessError):
        return "present"


def doctor():
    print(f"Carrier Scan environment check (Python {sys.version.split()[0]})")
    print("\nTools:")
    missing_core = []
    for name, req in (
        ("bcftools", True), ("samtools", True), ("bgzip", True), ("tabix", True),
        ("curl", True), ("cc", True), ("pigz", False), ("micromamba", False),
    ):
        ver = _tool_version(name)
        tag = "OK" if ver else ("MISSING" if req else "optional")
        if not ver and req:
            missing_core.append(name)
        print(f"  {tag:<8} {name:<12} {ver or '-'}")

    print("\nReference data:")
    checks = [
        ("GRCh38 FASTA", CP.FASTA.exists() and (CP.FASTA.parent / (CP.FASTA.name + ".fai")).exists()),
        ("Stage 1 universe", (CP.BUILD / "build_info.json").exists()),
        ("Stage 3 tables", (CP.STAGE3 / "stage3_gnomad.tsv.gz.tbi").exists() and (CP.STAGE3 / "revel_disease_cds.tsv.gz.tbi").exists()),
        ("Stage 4 readstage", (CP.READSTAGE_REF / "bait.kset").exists() and CP.READSTAGE_ENV.exists()),
    ]
    for label, ok in checks:
        print(f"  {'READY' if ok else 'not set':<8} {label}")

    print("\nDetected inputs:")
    gvcf = CP.find_gvcf()
    r1, r2 = CP.find_fastqs()
    print(f"  gVCF:    {gvcf.name if gvcf else '(none — pass --gvcf or set CARRYSCAN_GVCF)'}")
    print(f"  FASTQs:  {f'{r1.name}, {r2.name}' if (r1 and r2) else '(none — pass --r1/--r2 for Stage 4 / paralogs)'}")
    newest = CP.newest_run()
    print(f"  Latest:  {newest.name if newest else '(no runs yet)'}")
    return 1 if missing_core else 0


def _exec_module(mod, argv):
    sys.argv = [mod, *argv]
    runpy.run_module(mod, run_name="__main__", alter_sys=True)


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in ("-h", "--help"):
        print(USAGE.rstrip())
        return 0
    cmd, rest = args[0], args[1:]
    if cmd == "doctor":
        return doctor()
    if cmd in _PY_COMMANDS:
        _exec_module(_PY_COMMANDS[cmd], rest)
        return 0
    if cmd in _SH_COMMANDS:
        script = CP.REPO_ROOT / "bin" / _SH_COMMANDS[cmd]
        return subprocess.run(["bash", str(script), *rest]).returncode
    if cmd == "paralogs":
        sub_map = {"cn": "carrier.paralogs.cn_kmer", "cyp21a2": "carrier.paralogs.cyp21a2_reads"}
        if not rest or rest[0] in ("-h", "--help") or rest[0] not in sub_map:
            print("usage: carryscan paralogs <cn|cyp21a2> [args...]")
            return 0 if (rest and rest[0] in ("-h", "--help")) else 2
        _exec_module(sub_map[rest[0]], rest[1:])
        return 0
    if cmd == "test":
        return subprocess.run([sys.executable, str(CP.REPO_ROOT / "tests" / "run_tests.py"), *rest]).returncode
    print(f"Unknown command: {cmd}\n\n{USAGE.rstrip()}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
