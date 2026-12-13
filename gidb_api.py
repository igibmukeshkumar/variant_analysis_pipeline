#!/usr/bin/env python3
"""
GI-DB bulk downloader — genes and/or genomic regions, mixed in one input file.
Gene: max 5/request. Location: max 20 regions/request, each region max 100kb.
Max 5,000 variants/query. 100 requests/day per IP (resets UTC midnight).
No JSON on disk: output is a single CSV, resume state is plain text.
"""

import requests, csv, time, hashlib, argparse, re
from pathlib import Path
from datetime import datetime, timezone, timedelta

API = "https://ibdc.dbt.gov.in/gidb/api/query.php"
DAILY_LIMIT = 100
GENE_BATCH = 5
REGION_BATCH = 20
MAX_REGION_BP = 100_000
MAX_VARIANTS = 5000
IST = timezone(timedelta(hours=5, minutes=30))

STATE_DIR = Path("gidb_state")                  # keeps resume state out of the working dir
DONE_FILE = STATE_DIR / "done.txt"              # one completed batch-hash per line
USAGE_FILE = STATE_DIR / "usage.txt"            # single line: "YYYY-MM-DD,count"
CAPPED_GENES_FILE = STATE_DIR / "genes_exceeding_cap.txt"  # genes >5,000 variants even when queried alone
REGION_RE = re.compile(r"chr(\w+):(\d+)-(\d+)", re.I)
VARIANT_RE = re.compile(r"chr\w+:\d+-[ACGTN]+-[ACGTN]+", re.I)
RSID_RE = re.compile(r"rs\d+", re.I)
MAX_RETRIES = 5  # a job failing this many times is logged and skipped, not retried forever
SKIPPED_FILE = STATE_DIR / "skipped.txt"

# Documented GI-DB response fields (from the API docs) — fixed, not discovered
FIELDS = ["GIDB_ID", "CHROM", "POS", "REF", "ALT", "SYMBOL", "freq", "AN", "NS",
          "NS_GT", "AC", "HOM_A1", "HOM_A2", "HET", "HAP_A1", "HAP_A2",
          "Consequence", "IMPACT", "HGVSc", "HGVSp", "Existing_variation",
          "ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNDN"]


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


# Identifies a (kind, batch) job by a short hash, used as its "done" marker
def job_key(job):
    return hashlib.md5(f"{job[0]}:{','.join(job[1])}".encode()).hexdigest()


def load_done():
    return set(DONE_FILE.read_text().splitlines()) if DONE_FILE.exists() else set()


def mark_done(key):
    with open(DONE_FILE, "a") as f:
        f.write(key + "\n")


# Tracks today's request count, plain text, so we never exceed the 100/day quota
def load_usage():
    today = datetime.now(timezone.utc).date().isoformat()
    if USAGE_FILE.exists():
        date, count = USAGE_FILE.read_text().strip().split(",")
        if date == today:
            return today, int(count)
    return today, 0


def save_usage(today, count):
    USAGE_FILE.write_text(f"{today},{count}")


# Quota resets at UTC midnight (= 5:30 AM IST), so sleep until then
def wait_until_utc_midnight():
    now = datetime.now(timezone.utc)
    reset_utc = datetime.combine(now.date() + timedelta(days=1), datetime.min.time(), tzinfo=timezone.utc)
    print(f"Daily quota hit. Resumes at {reset_utc.astimezone(IST).strftime('%Y-%m-%d %H:%M')} IST.")
    time.sleep((reset_utc - now).total_seconds() + 5)


# Sends one gene or region batch request; None on quota hit or incomplete response (caller retries)
def fetch_batch(session, job, today, count):
    kind, batch = job
    api_type, param = ("gene", "genes") if kind == "Gene" else ("location", "locations")
    count += 1
    save_usage(today, count)
    r = session.post(API, json={"type": api_type, param: list(batch)}, timeout=180)
    if r.status_code == 429:
        return None, count
    r.raise_for_status()
    data = r.json()
    results = data.get("results", {})
    if not isinstance(results, dict) or not all(v in results for v in batch):
        return None, count
    return results, count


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
    unsupported = [e for e in entries if identify(e) == "Unsupported"]
    for e in unsupported:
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

    # Main loop: one job at a time, respecting the daily quota, auto-splitting capped regions
    session = requests.Session()
    retries = {}  # job_key -> consecutive failure count, so a bad job can't loop forever
    today, count = load_usage()
    while pending:
        today, count = load_usage()
        if count >= DAILY_LIMIT:
            wait_until_utc_midnight()
            continue

        job = pending[0]
        key = job_key(job)
        try:
            results, count = fetch_batch(session, job, today, count)
        except Exception as e:  # catch-all: nothing unexpected kills a multi-day run
            print("Error:", e)
            time.sleep(15)
            continue

        if results is None:
            retries[key] = retries.get(key, 0) + 1
            if retries[key] >= MAX_RETRIES:
                pending.pop(0)
                with open(SKIPPED_FILE, "a") as f:
                    f.write(f"{job}\n")
                print(f"Giving up on {job} after {MAX_RETRIES} failed attempts — logged to {SKIPPED_FILE}")
                continue
            print(f"Job incomplete or rate-limited ({retries[key]}/{MAX_RETRIES}), retrying shortly:", job)
            time.sleep(10)
            continue

        pending.pop(0)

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
                        with open(CAPPED_GENES_FILE, "a") as f:
                            f.write(gene + "\n")
                        print(f"WARNING: {gene} exceeds the 5,000-variant cap even queried alone — "
                              f"logged to {CAPPED_GENES_FILE}, needs a region-based re-query.")

        append_rows(output_file, results, skip)
        mark_done(job_key(job))
        print(f"Done {job[0]} {job[1]} | today {count}/{DAILY_LIMIT} | {len(pending)} left")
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
