"""Optional live Ensembl REST frequency lookups for variants outside local Stage-3 tables.

Stage-3 local tables cover disease-gene coding regions (+-40 bp). Stage-2 ClinVar calls
can fall anywhere in the genome; without live lookup, such calls are marked 'not_looked_up'
instead of falsely appearing rare. When explicitly enabled (--live-freq), this module
queries Ensembl REST (gnomAD v4 exomes + genomes, 1000 Genomes phase 3) via curl and
caches results locally in results/local/cache/live_freq_cache.json.
"""
import json
import math
import subprocess
import time

REST = "https://rest.ensembl.org"
GRPMAX = ("afr", "amr", "eas", "nfe", "sas")
STATUS_LIVE = "present_live"
STATUS_LIVE_ABSENT = "live_absent"
STATUS_LIVE_NOGNOMAD = "live_no_gnomad"
STATUS_NOT_LOOKED = "not_looked_up"


def _curl(url):
    for i in range(3):
        p = subprocess.run(
            ["curl", "-s", "-m", "40", "-H", "Accept: application/json", url],
            capture_output=True,
        )
        out = p.stdout.decode("utf-8", errors="replace")
        try:
            return json.loads(out)
        except ValueError:
            time.sleep(1 + 2 * i)
    return None


def faf95(ac, an):
    if not an or not ac:
        return 0.0
    lo, hi = 0.0, float(ac)
    for _ in range(60):
        lam = (lo + hi) / 2
        term, cdf = math.exp(-lam), 0.0
        for i in range(ac):
            cdf += term
            term *= lam / (i + 1)
        if 1 - cdf < 0.05:
            lo = lam
        else:
            hi = lam
    return lo / an


def ensembl_trim(pos, ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    return pos + i, (ref[i:] or "-"), (alt[i:] or "-")


def _blank():
    return {
        "gnomad_status": STATUS_NOT_LOOKED,
        "gnomad_af": "",
        "gnomad_popmax": "",
        "gnomad_popmax_group": "",
        "gnomad_faf95": "",
        "gnomad_nhomalt": "",
        "gnomad_af_nfe": "",
        "gnomad_af_amr": "",
        "gnomad_af_afr": "",
        "spliceai": "",
        "pangolin": "",
        "_pop1": None,
        "_pop2": None,
        "_rsid": "",
    }


def summarize(pops_raw, alt, pop_pair=("PUR", "IBS")):
    counts = {}
    for p in pops_raw:
        name = p.get("population", "")
        if not name.startswith(("gnomADe:", "gnomADg:", "1000GENOMES:phase_3:")):
            continue
        n = p.get("allele_count")
        if n is None:
            continue
        src, grp = name.split(":", 1) if not name.startswith("1000G") else ("1kg", name.split(":")[-1])
        c = counts.setdefault((src, grp), [0, 0])
        c[1] += n
        if p.get("allele") == alt:
            c[0] += n
    gn = {}
    for (src, grp), (a, t) in counts.items():
        if src in ("gnomADe", "gnomADg"):
            g = gn.setdefault(grp, [0, 0])
            g[0] += a
            g[1] += t
    f = _blank()
    if "ALL" in gn and gn["ALL"][1]:
        f["gnomad_status"] = STATUS_LIVE
        f["gnomad_af"] = round(gn["ALL"][0] / gn["ALL"][1], 7)
        best = None
        for grp in GRPMAX:
            if grp in gn and gn[grp][1]:
                af = gn[grp][0] / gn[grp][1]
                if best is None or af > best[0]:
                    best = (af, grp)
        if best:
            f["gnomad_popmax"], f["gnomad_popmax_group"] = round(best[0], 7), best[1]
        fafs = [faf95(gn[g][0], gn[g][1]) for g in GRPMAX if g in gn and gn[g][1]]
        f["gnomad_faf95"] = round(max(fafs), 7) if fafs else ""
        for grp, key in (("nfe", "gnomad_af_nfe"), ("amr", "gnomad_af_amr"), ("afr", "gnomad_af_afr")):
            if grp in gn and gn[grp][1]:
                f[key] = round(gn[grp][0] / gn[grp][1], 7)
    else:
        f["gnomad_status"] = STATUS_LIVE_NOGNOMAD
    for grp, key in ((pop_pair[0], "_pop1"), (pop_pair[1], "_pop2")):
        c = counts.get(("1kg", grp))
        if c and c[1]:
            f[key] = c
    return f


def lookup(chrom, pos, ref, alt, pop_pair=("PUR", "IBS")):
    s, r, a = ensembl_trim(pos, ref, alt)
    c = chrom.replace("chr", "")
    end = s + max(len(r) - 1, 0) if r != "-" else s
    hits = _curl(f"{REST}/overlap/region/human/{c}:{min(s, pos)}-{max(end, pos)}?feature=variation")
    if not isinstance(hits, list):
        return None
    ids = [
        h["id"] for h in hits
        if isinstance(h, dict) and a in (h.get("alleles") or []) and int(h.get("start", -1)) == s
    ]
    if not ids:
        f = _blank()
        f["gnomad_status"] = STATUS_LIVE_ABSENT
        return f
    first = None
    for vid in ids[:4]:
        d = _curl(f"{REST}/variation/human/{vid}?pops=1")
        if not isinstance(d, dict) or "populations" not in d:
            continue
        f = summarize(d["populations"], a, pop_pair=pop_pair)
        f["_rsid"] = vid
        if f["gnomad_status"] == STATUS_LIVE:
            return f
        first = first or f
    return first


class LiveFreq:
    def __init__(self, cache_path, enabled=False, pop_pair=("PUR", "IBS")):
        self.path = cache_path
        self.enabled = enabled
        self.pop_pair = pop_pair
        self.cache = {}
        self.failed = 0
        self.fetched = 0
        self._failed_keys = set()
        try:
            self.cache = json.loads(cache_path.read_text())
        except (OSError, ValueError):
            self.cache = {}

    @staticmethod
    def _k(k):
        return f"{k[0]}:{int(k[1])}:{k[2]}:{k[3]}"

    def get(self, k):
        key = self._k(k)
        if key in self.cache:
            return dict(self.cache[key])
        if not self.enabled or key in self._failed_keys:
            return _blank()
        f = lookup(k[0], int(k[1]), k[2], k[3], pop_pair=self.pop_pair)
        if f is None:
            self.failed += 1
            self._failed_keys.add(key)
            return _blank()
        self.fetched += 1
        self.cache[key] = f
        return dict(f)

    def save(self):
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self.cache))
        except OSError:
            pass


def _selftest(live=False):
    ok = True
    fake = [
        {"population": "gnomADe:nfe", "allele": "A", "allele_count": 30},
        {"population": "gnomADe:nfe", "allele": "G", "allele_count": 970},
        {"population": "gnomADg:nfe", "allele": "A", "allele_count": 10},
        {"population": "gnomADg:nfe", "allele": "G", "allele_count": 990},
        {"population": "gnomADe:fin", "allele": "A", "allele_count": 500},
        {"population": "gnomADe:fin", "allele": "G", "allele_count": 500},
        {"population": "gnomADe:ALL", "allele": "A", "allele_count": 530},
        {"population": "gnomADe:ALL", "allele": "G", "allele_count": 2460},
        {"population": "1000GENOMES:phase_3:PUR", "allele": "A", "allele_count": 13},
        {"population": "1000GENOMES:phase_3:PUR", "allele": "G", "allele_count": 195},
    ]
    f = summarize(fake, "A")
    checks = [
        ("joint NFE AF sums exome+genome (40/2000)", abs(f["gnomad_af_nfe"] - 0.02) < 1e-9),
        ("Finnish excluded from popmax", f["gnomad_popmax_group"] == "nfe"),
        ("filtering AF below popmax", 0 < f["gnomad_faf95"] < f["gnomad_popmax"]),
        ("1000G subpop counts kept", f["_pop1"] == [13, 208]),
        ("homozygotes blank (not served by Ensembl)", f["gnomad_nhomalt"] == ""),
    ]
    if live:
        g = lookup("chr6", 26092913, "G", "A")
        checks.append(("live: HFE C282Y found", g is not None and g["gnomad_status"] == STATUS_LIVE))
        checks.append(("live: HFE C282Y NFE popmax > 3%", g is not None and (g["gnomad_popmax"] or 0) > 0.03))
        n = lookup("chr6", 26092913, "G", "C")
        checks.append(("live: absent allele marked live_absent", n is not None and n["gnomad_status"] in (STATUS_LIVE_ABSENT, STATUS_LIVE_NOGNOMAD)))
    for name, good in checks:
        print(("PASS " if good else "FAIL ") + name)
        ok &= bool(good)
    return ok


if __name__ == "__main__":
    import sys
    sys.exit(0 if _selftest(live="--live" in sys.argv) else 1)
