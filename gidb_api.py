#!/usr/bin/env python3
"""
GI-DB bulk downloader — genes and/or genomic regions, mixed in one input file.
Gene: max 5/request. Location: max 20 regions/request, each region max 100kb.
Max 5,000 variants/query. 100 requests/day per IP (resets UTC midnight).
A gene that exceeds the 5,000-variant cap is automatically re-queried as a
region using UCSC refGene coordinates, kept in memory only (no .bed on disk).
Output is a single CSV; resume state is plain text, no JSON anywhere.
"""

import requests, csv, time, hashlib, argparse, re, gzip
from pathlib import Path
from datetime import datetime, timezone, timedelta

API = "https://ibdc.dbt.gov.in/gidb/api/query.php"
REFGENE_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz"
DAILY_LIMIT = 100
GENE_BATCH = 5
REGION_BATCH = 20
MAX_REGION_BP = 100_000
MAX_VARIANTS = 5000
MAX_RETRIES = 5  # a job failing this many times is logged and skipped, not retried forever
IST = timezone(timedelta(hours=5, minutes=30))

STATE_DIR = Path("gidb_state")
DONE_FILE = STATE_DIR / "done.txt"              # one completed batch-hash per line
USAGE_FILE = STATE_DIR / "usage.txt"            # single line: "YYYY-MM-DD,count"
SKIPPED_FILE = STATE_DIR / "skipped.txt"        # jobs that failed MAX_RETRIES times
CAPPED_GENES_FILE = STATE_DIR / "genes_exceeding_cap.txt"  # capped genes with no UCSC match

REGION_RE = re.compile(r"chr(\w+):(\d+)-(\d+)", re.I)
VARIANT_RE = re.compile(r"chr\w+:\d+-[ACGTN]+-[ACGTN]+", re.I)
RSID_RE = re.compile(r"rs\d+", re.I)
MAIN_CHROMS = re.compile(r"^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)$")

# Documented GI-DB response fields (from the API docs) — fixed, not discovered
FIELDS = ["GIDB_ID", "CHROM", "POS", "REF", "ALT", "SYMBOL", "freq", "AN", "NS",
          "NS_GT", "AC", "HOM_A1", "HOM_A2", "HET", "HAP_A1", "HAP_A2",
          "Consequence", "IMPACT", "HGVSc", "HGVSp", "Existing_variation",
          "ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNDN"]

_gene_coords = None  # in-memory cache, populated only if a gene actually needs it


# Classifies an input line. Only Gene and Region are real API query types —
# Variant (chrN:pos-ref-alt) and rsID are website-only search modes, not supported here.
def identify(x):
    if REGION_RE.fullmatch(x):
        return "Region"
    if VARIANT_RE.fullmatch(x) or RSID_RE.fullmatch(x):
        return "Unsupported"
    return "Gene"


# Splits a region into <=100kb pieces to satisfy the per-region size limit
def split_region(region, size=MAX_REGION_BP):
    chrom, start, end = REGION_RE.fullmatch(region).groups()
    start, end, pieces, pos = int(start), int(end), [], int(start)
    while pos < end:
        nxt = min(pos + size, end)
        pieces.append(f"chr{chrom}:{pos}-{nxt}")
        pos = nxt
    return pieces


# Halves a region in two; used when a query hits the 5,000-variant cap (likely truncated)
def halve_region(region):
    chrom, start, end = REGION_RE.fullmatch(region).groups()
    start, end = int(start), int(end)
    mid = (start + end) // 2
    return [f"chr{chrom}:{start}-{mid}", f"chr{chrom}:{mid}-{end}"]


# Downloads UCSC refGene once and computes each gene's min/max span in memory — no file written
def load_gene_coords():
    global _gene_coords
    if _gene_coords is not None:
        return _gene_coords
    print("Fetching gene coordinates from UCSC (one-time, in memory, no file written)...")
    raw = requests.get(REFGENE_URL, timeout=120).content
    text = gzip.decompress(raw).decode()
    spans = {}
    for line in text.splitlines():
        f = line.split("\t")
        chrom, start, end, gene = f[2], int(f[4]), int(f[5]), f[12]
        if not MAIN_CHROMS.match(chrom):
            continue
        if gene not in spans:
            spans[gene] = [chrom, start, end]
        else:
            spans[gene][1] = min(spans[gene][1], start)
            spans[gene][2] = max(spans[gene][2], end)
    _gene_coords = spans
    print(f"Loaded coordinates for {len(spans)} genes.")
    return spans


# Identifies a (kind, batch) job by a short hash, used as its "done" marker
def job_key(job):
    return hashlib.md5(f"{job[0]}:{','.join(job[1])}".encode()).hexdigest()


def load_done():
    return set(DONE_FILE.read_text().splitlines()) if DONE_FILE.exists() else set()


def mark_done(key):
    with open(DONE_FILE, "a") as f:
        f.write(key + "\n")


# Tracks today's request counts, PER TYPE: gene and location each have their own
# separate 100/day quota on the server — confirmed via the server's own error body.
def load_usage():
    today = datetime.now(timezone.utc).date().isoformat()
    if USAGE_FILE.exists():
        parts = USAGE_FILE.read_text().strip().split(",")
        if len(parts) == 3 and parts[0] == today:
            return today, int(parts[1]), int(parts[2])
    return today, 0, 0


def save_usage(today, gene_count, loc_count):
    USAGE_FILE.write_text(f"{today},{gene_count},{loc_count}")


# Quota resets at UTC midnight (= 5:30 AM IST), so sleep until then
def wait_until_utc_midnight():
    now = datetime.now(timezone.utc)
    reset_utc = datetime.combine(now.date() + timedelta(days=1), datetime.min.time(), tzinfo=timezone.utc)
    print(f"Daily quota hit. Resumes at {reset_utc.astimezone(IST).strftime('%Y-%m-%d %H:%M')} IST.")
    time.sleep((reset_utc - now).total_seconds() + 5)


# Sends one gene or region batch request. Returns (status, gene_count, loc_count):
#   dict of results on success
#   "daily_limit" — the real server-side per-type quota is exhausted (not a failure, just wait)
#   "rate_limited" / "incomplete" — a genuine transient problem, worth retrying
def fetch_batch(session, job, today, gene_count, loc_count):
    kind, batch = job
    api_type, param = ("gene", "genes") if kind == "Gene" else ("location", "locations")
    r = session.post(API, json={"type": api_type, param: list(batch)}, timeout=180)
    if kind == "Gene":
        gene_count += 1
    else:
        loc_count += 1
    save_usage(today, gene_count, loc_count)

    if r.status_code == 429:
        try:
            body = r.json()
        except Exception:
            body = {}
        if "daily limit exceeded" in body.get("error", "").lower():
            used = body.get("used")  # sync to the server's real count, ours may be stale/split across runs
            if used is not None:
                if kind == "Gene":
                    gene_count = used
                else:
                    loc_count = used
                save_usage(today, gene_count, loc_count)
            print(f"  -> Real daily {api_type} quota exhausted ({body}). Not a failure — waiting for reset.")
            return "daily_limit", gene_count, loc_count
        print(f"  -> HTTP 429. Body: {r.text[:300]}")
        return "rate_limited", gene_count, loc_count

    r.raise_for_status()
    data = r.json()
    results = data.get("results", {})
    if not isinstance(results, dict) or not all(v in results for v in batch):
        print(f"  -> HTTP {r.status_code}, incomplete body: {r.text[:300]}")
        return "incomplete", gene_count, loc_count
    return results, gene_count, loc_count


# Appends this batch's variant rows straight to the CSV; writes the header once if new
def append_rows(output_file, results, skip_queries):
    is_new = not Path(output_file).exists()
    with open(output_file, "a", newline="") as f:
        w = csv.writer(f)
        if is_new:
            w.writerow(["QUERY"] + FIELDS)
        for query, info in results.items():
            if query in skip_queries:
                continue
            for variant in info.get("variants", []):
                w.writerow([query] + [variant.get(c, "") for c in FIELDS])


def main(input_file, output_file):
    STATE_DIR.mkdir(exist_ok=True)

    # Read mixed input, dedupe, classify each line as Gene or Region
    entries = list(dict.fromkeys(
        e.strip() for e in Path(input_file).read_text().splitlines()
        if e.strip() and not e.startswith("#")
    ))
    genes = [e for e in entries if identify(e) == "Gene"]
    regions = [e for e in entries if identify(e) == "Region"]
    for e in entries:
        if identify(e) == "Unsupported":
            print(f"Skipping (not a supported query type — no Variant/rsID endpoint): {e}")

    # Pre-split any region over 100kb before batching
    expanded_regions = []
    for r in regions:
        expanded_regions += split_region(r)

    jobs = [("Gene", tuple(genes[i:i + GENE_BATCH])) for i in range(0, len(genes), GENE_BATCH)]
    jobs += [("Region", tuple(expanded_regions[i:i + REGION_BATCH])) for i in range(0, len(expanded_regions), REGION_BATCH)]

    done = load_done()
    pending = [j for j in jobs if job_key(j) not in done]
    print(f"Genes: {len(genes)} | Regions: {len(expanded_regions)} | Jobs pending: {len(pending)}")

    # Main loop: one job at a time, respecting each type's OWN daily quota, auto-splitting capped regions
    session = requests.Session()
    retries = {}  # job_key -> consecutive failure count, so a bad job can't loop forever
    while pending:
        today, gene_count, loc_count = load_usage()

        # Gene and Region have separate quotas, so don't block on whichever job is simply
        # first in line — find the next one whose type still has room today, if any
        job = next((j for j in pending
                    if (gene_count if j[0] == "Gene" else loc_count) < DAILY_LIMIT), None)
        if job is None:
            print(f"Both daily quotas exhausted (gene: {gene_count}/{DAILY_LIMIT}, "
                  f"location: {loc_count}/{DAILY_LIMIT}).")
            wait_until_utc_midnight()
            continue

        kind = job[0]
        used, limit_kind = (gene_count, "gene") if kind == "Gene" else (loc_count, "location")
        key = job_key(job)
        try:
            result, gene_count, loc_count = fetch_batch(session, job, today, gene_count, loc_count)
        except Exception as e:  # catch-all: nothing unexpected kills a multi-day run
            print("Error:", e)
            time.sleep(15)
            continue

        if result == "daily_limit":
            # Real per-type quota hit mid-run. This job is fine — just wait, don't count it as a failure.
            wait_until_utc_midnight()
            continue

        if result in ("rate_limited", "incomplete"):
            reason = "server-side rate limit (HTTP 429)" if result == "rate_limited" \
                else "incomplete/empty response from server"
            retries[key] = retries.get(key, 0) + 1
            if retries[key] >= MAX_RETRIES:
                pending.remove(job)
                with open(SKIPPED_FILE, "a") as f:
                    f.write(f"{job}\n")
                print(f"Giving up on {job} after {MAX_RETRIES} failed attempts ({reason}) — logged to {SKIPPED_FILE}")
                continue
            backoff = min(60, 10 * (2 ** (retries[key] - 1)))  # 10, 20, 40, 60, 60s
            print(f"Retry {retries[key]}/{MAX_RETRIES} — {reason} — today {limit_kind}: "
                  f"{used}/{DAILY_LIMIT}, waiting {backoff}s:", job)
            time.sleep(backoff)
            continue

        results = result
        pending.remove(job)

        # Region hit the 5,000-variant cap: exclude it here, requeue its two halves instead
        skip = set()
        if job[0] == "Region":
            for loc, info in results.items():
                if info.get("count", 0) >= MAX_VARIANTS:
                    skip.add(loc)
                    pending += [("Region", (half,)) for half in halve_region(loc)]

        # Gene hit the cap: a batch-of-5 total can trip it even if no single gene is huge, so
        # re-check that one gene alone before concluding it's genuinely oversized
        if job[0] == "Gene":
            for gene, info in results.items():
                if info.get("count", 0) >= MAX_VARIANTS:
                    skip.add(gene)
                    if len(job[1]) > 1:
                        pending.append(("Gene", (gene,)))
                    else:
                        coords = load_gene_coords()
                        if gene in coords:
                            chrom, start, end = coords[gene]
                            size_kb = (end - start) / 1000
                            pieces = split_region(f"{chrom}:{start}-{end}")
                            pending += [("Region", (p,)) for p in pieces]
                            print(f"{gene} exceeds cap — region is {size_kb:.1f} kb "
                                  f"({chrom}:{start}-{end}), auto re-queried as {len(pieces)} piece(s)")
                        else:
                            with open(CAPPED_GENES_FILE, "a") as f:
                                f.write(gene + "\n")
                            print(f"WARNING: {gene} exceeds cap and has no UCSC coordinate match — "
                                  f"logged to {CAPPED_GENES_FILE}")

        append_rows(output_file, results, skip)
        mark_done(key)
        used_now = gene_count if job[0] == "Gene" else loc_count
        print(f"Done {job[0]} {job[1]} | today {limit_kind}: {used_now}/{DAILY_LIMIT} | {len(pending)} left")
        time.sleep(2)

    print(f"\nDOWNLOAD COMPLETE: {output_file}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Bulk-download GI-DB variants for a mixed list of genes and/or regions (resumable, no JSON files).",
        epilog="python gidb_bulk.py -i queries.txt -o results.csv\n"
               "queries.txt: one gene symbol or chrN:start-end region per line"
    )
    parser.add_argument("-i", "--input", required=True, help="Text file, one gene or region per line")
    parser.add_argument("-o", "--output", default="GIDB_results.csv", help="Output CSV filename")
    args = parser.parse_args()
    main(args.input, args.output)
