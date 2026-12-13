#!/usr/bin/env python3
"""List, check and convert chromosome-scale animal genomes deposited outside INSDC.

  catalog   read one source (gwh, dnazoo, figshare) into a catalog TSV
  taxonomy  add NCBI taxids to catalog TSVs and merge them
  lengths   read DNA Zoo layout files for chromosome lengths (no FASTA download)
  dedup     check the merged catalog against the NCBI listing and chromosome map
  papers    add paper DOIs (from PubMed IDs) and titles
  export    write a checked catalog as a readable database for one source
  figshare-inventory  every figshare item the searches found, with a rule-based call on whether it shares a genome
  fetch     download one row's files into a permanent store, checking MD5 sums and logging the speed
  convert   turn downloaded files into the files the Chrombase build writes for an NCBI assembly

Example:
  external_genomes.py catalog --source gwh --cache cache/ --out gwh.tsv
  external_genomes.py taxonomy --taxdump taxdump/ --out catalog.tsv gwh.tsv dnazoo.tsv figshare.tsv
  external_genomes.py lengths --cache cache/ --catalog catalog.tsv --out dnazoo_lengths.tsv
  external_genomes.py dedup --catalog catalog.tsv --taxdump taxdump/ \\
      --ncbi-listing 33208_<date>.tsv --chromosome-map 33208_<date>_chromosome_map.tsv \\
      --lengths dnazoo_lengths.tsv --out checked.tsv
  external_genomes.py convert --accession FIGSHARE:123.1 --genome g.fa.gz [--gff a.gff3] [--protein p.fa] \\
      [--source figshare] [--chromosome-count 14] --out-dir DIR

Nothing here is cleared for a database build. See docs/external-genomes.md.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import catalog as cat  # noqa: E402
from external_genomes.http import Client  # noqa: E402


def _progress(message):
    print(message, file=sys.stderr, flush=True)


def cmd_catalog(args):
    client = Client(args.cache, min_interval=args.interval)
    if args.source == "gwh":
        from external_genomes import gwh
        rows = gwh.catalog(client, limit=args.limit, progress=_progress, workers=args.workers)
    elif args.source == "dnazoo":
        from external_genomes import dnazoo
        rows = dnazoo.catalog(client, limit=args.limit, progress=_progress)
    elif args.source == "gigadb":
        from external_genomes import gigadb
        rows = gigadb.catalog(client, limit=args.limit, progress=_progress)
    elif args.source == "listed":
        from external_genomes import listed
        rows = listed.catalog(args.listed or listed.DEFAULT)
    elif args.source == "genomeark":
        from external_genomes import genomeark
        rows = genomeark.catalog(client, limit=args.limit, progress=_progress)
    else:
        from external_genomes import figshare
        rows = figshare.catalog(client, progress=_progress)          # one item at a time
    cat.write(rows, args.out)
    _progress(f"{len(rows)} rows written to {args.out}")


def cmd_taxonomy(args):
    from external_genomes.taxonomy import Taxonomy, annotate
    taxonomy = Taxonomy(args.taxdump)
    rows = [row for path in args.catalogs for row in cat.read(path)]
    annotate(rows, taxonomy)
    cat.write(rows, args.out)
    _progress(f"{len(rows)} rows written to {args.out}")


def cmd_lengths(args):
    from external_genomes import dnazoo
    client = Client(args.cache, min_interval=args.interval)
    with open(args.out, "w") as out:
        out.write("catalog_id\tlengths\n")
        for row in cat.read(args.catalog):
            if row["assembly_layout_url"] and row.get("lineage_metazoa") != "False":
                try:
                    lengths = dnazoo.layout_lengths(client.get(row["assembly_layout_url"]))
                except ValueError as error:
                    _progress(f"{row['catalog_id']}: layout not read ({error})")
                    continue
                count = int(row["chromosome_count"]) if row["chromosome_count"] else 60
                out.write(f"{row['catalog_id']}\t{','.join(map(str, lengths[:max(count + 5, 10)]))}\n")


def cmd_dedup(args):
    from external_genomes import dedup
    from external_genomes.taxonomy import Taxonomy
    taxonomy = Taxonomy(args.taxdump)
    rows = cat.read(args.catalog)
    listing = dedup.load_listing(args.ncbi_listing)
    chromosome_map = dedup.load_chromosome_map(args.chromosome_map) if args.chromosome_map else {}
    lengths = {}
    for path in args.lengths or []:
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                lengths[row["catalog_id"]] = [int(x) for x in row["lengths"].split(",") if x]
    dedup.check(rows, listing, taxonomy, chromosome_map, lengths)
    columns = cat.COLUMNS + dedup.RESULT_COLUMNS
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows({k: cat._cell(row.get(k, "")) for k in columns} for row in rows)
    from collections import Counter
    for (source, cls), n in sorted(Counter((r["source"], r["dedup_class"]) for r in rows).items()):
        print(f"{source}\t{cls}\t{n}")


def cmd_figshare_inventory(args):
    from external_genomes import figshare
    import csv
    client = Client(args.cache, min_interval=args.interval, offline=args.offline)
    rows = figshare.inventory(client, progress=_progress)
    if args.crossref_cache:
        figshare.crossref_titles(rows, Client(args.crossref_cache, min_interval=0.2),
                                 progress=_progress)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=figshare.INVENTORY_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    counts = {}
    for row in rows:
        counts[row["genome_assembly"]] = counts.get(row["genome_assembly"], 0) + 1
    for verdict, n in sorted(counts.items()):
        print(f"{verdict}\t{n}")


def cmd_papers(args):
    from external_genomes import papers
    rows = cat.read(args.catalog)
    papers.fill(rows, Client(args.cache, min_interval=0.3), progress=_progress)
    cat.write(rows, args.out)
    linked = [r for r in rows if r["pmid"] or r["doi"]]
    print(f"{len(rows)} rows: {len(linked)} name a paper by PubMed ID or DOI, {sum(1 for r in linked if r['paper_title'])} "
          f"of those with a title; {sum(1 for r in rows if r['paper_title'] and r not in linked)} more give only a title")


def cmd_export(args):
    from external_genomes import dedup
    rows = [r for r in cat.read(args.catalog) if not args.source or r["source"] == args.source]
    notes = _conversion_notes(args.notes)
    for row in rows:                               # what checking the downloaded files found overrides the listing
        note = notes.get(row["catalog_id"], {})
        if note.get("exclude") and row.get("selection", "").startswith("candidate"):
            row["selection"] = f"left out after checking the files: {note['exclude']} ({note['evidence']})"
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=dedup.EXPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dedup.export_row(r) for r in rows)
    print(f"{len(rows)} rows written to {args.out}")


def cmd_fetch(args):
    from concurrent.futures import ThreadPoolExecutor
    from external_genomes import fetch
    rows = cat.read(args.catalog)
    if args.id:
        wanted = [r for r in rows if r["catalog_id"] in set(args.id)]
        missing = set(args.id) - {r["catalog_id"] for r in wanted}
        if missing:
            sys.exit(f"not in {args.catalog}: {', '.join(sorted(missing))}")
    elif args.candidates:
        wanted = [r for r in rows if r.get("selection", "").startswith("candidate")]
    else:
        sys.exit("give --id or --candidates")
    client = Client(args.cache)

    def one(row):
        try:
            return row["catalog_id"], "ok", fetch.fetch_row(row, client, args.store, args.client_label)
        except Exception as error:                  # one failed genome must not stop the rest; the log keeps it
            return row["catalog_id"], f"failed: {error}", {}

    failed = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for n, (catalog_id, outcome, result) in enumerate(pool.map(one, wanted), 1):
            failed += outcome != "ok"
            print(f"{n}/{len(wanted)}\t{catalog_id}\t{outcome}\t{len(result)} files", flush=True)
    print(f"{len(wanted) - failed} of {len(wanted)} rows complete; rerun to resume the rest")
    if failed:
        sys.exit(1)


def cmd_convert(args):
    from external_genomes import convert
    if args.catalog:
        return _convert_many(args)
    if not (args.accession and args.genome):
        sys.exit("give --accession and --genome, or --catalog with --candidates or --id")
    report = convert.convert(args.accession, args.genome, args.out_dir, gff=args.gff, protein=args.protein,
                             source=args.source, chromosome_count=args.chromosome_count,
                             organism=args.organism, threads=args.threads)
    print(json.dumps(report, indent=2))


def _conversion_notes(path):
    """{catalog_id: note} from the hand-kept conversion notes: a stated chromosome count, or why a row is left out."""
    if not path or not Path(path).exists():
        return {}
    with open(path, newline="") as handle:
        return {r["catalog_id"]: r for r in csv.DictReader(handle, delimiter="\t")}


def _convert_many(args):
    """Convert every downloaded candidate (or each --id); one failure does not stop the rest."""
    from concurrent.futures import ThreadPoolExecutor
    from external_genomes import prepare
    rows = cat.read(args.catalog)
    wanted = [r for r in rows if (args.id and r["catalog_id"] in set(args.id))
              or (args.candidates and r.get("selection", "").startswith("candidate"))]
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    notes = _conversion_notes(args.notes)
    excluded = [r for r in wanted if notes.get(r["catalog_id"], {}).get("exclude")]
    for row in excluded:
        note = notes[row["catalog_id"]]
        print(f"{row['catalog_id']}\texcluded: {note['exclude']} ({note['evidence']})", flush=True)
    wanted = [r for r in wanted if r not in excluded]
    for row in wanted:                             # a count found by hand, where the catalog states none
        count = notes.get(row["catalog_id"], {}).get("chromosome_count")
        if count and not row.get("chromosome_count"):
            row["chromosome_count"] = count
    from external_genomes import convert
    done = [r for r in wanted if (out / convert.file_accession(r["catalog_id"]) /
                                  f"{convert.file_accession(r['catalog_id'])}.conversion.json").exists()]
    waiting = [r for r in wanted if r not in done and "genome" not in prepare.local_files(r, args.store)]
    wanted = [r for r in wanted if r not in done and r not in waiting]
    print(f"{len(done)} already converted, {len(waiting)} not downloaded yet, {len(wanted)} to convert", flush=True)

    def one(row):
        try:
            report = prepare.convert_row(row, args.store, out, threads=args.threads)
            return {"catalog_id": row["catalog_id"], "outcome": "ok", "chromosomes": report.get("chromosomes", ""),
                    "proteins": report.get("proteins_on_chromosomes", ""), "method": report.get("chromosome_call", ""),
                    "warnings": "; ".join(report.get("warnings", [])), "files_used": json.dumps(report["files_used"])}
        except Exception as error:
            return {"catalog_id": row["catalog_id"], "outcome": f"failed: {error}"}

    columns = ["catalog_id", "outcome", "chromosomes", "proteins", "method", "warnings", "files_used"]
    log = out / "conversions.tsv"
    new = not log.exists()
    with open(log, "a", newline="") as handle, ThreadPoolExecutor(max_workers=args.workers) as pool:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n", restval="")
        if new:
            writer.writeheader()
        for n, result in enumerate(pool.map(one, wanted), 1):
            writer.writerow(result)
            handle.flush()
            print(f"{n}/{len(wanted)}\t{result['catalog_id']}\t{result['outcome']}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("catalog")
    p.add_argument("--source", choices=["gwh", "dnazoo", "figshare", "gigadb", "genomeark", "listed"], required=True)
    p.add_argument("--listed", help="hand-made list for --source listed (default data/external_genomes_listed.tsv)")
    p.add_argument("--cache", required=True, help="folder for cached responses; a rerun repeats no request")
    p.add_argument("--out", required=True)
    p.add_argument("--interval", type=float, default=0.5, help="seconds between requests (default 0.5)")
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--limit", type=int)
    p.set_defaults(func=cmd_catalog)
    p = sub.add_parser("taxonomy")
    p.add_argument("--taxdump", required=True, help="folder with NCBI names.dmp, nodes.dmp and merged.dmp")
    p.add_argument("--out", required=True)
    p.add_argument("catalogs", nargs="+")
    p.set_defaults(func=cmd_taxonomy)
    p = sub.add_parser("lengths")
    p.add_argument("--cache", required=True)
    p.add_argument("--catalog", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--interval", type=float, default=0.3)
    p.set_defaults(func=cmd_lengths)
    p = sub.add_parser("dedup")
    p.add_argument("--catalog", required=True)
    p.add_argument("--taxdump", required=True)
    p.add_argument("--ncbi-listing", required=True, help="the scrape's input/<taxid>_<date>.tsv")
    p.add_argument("--chromosome-map", help="the scrape's output/<taxid>_<date>_chromosome_map.tsv")
    p.add_argument("--lengths", action="append", help="catalog_id<TAB>comma-separated chromosome lengths")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_dedup)
    p = sub.add_parser("papers", help="add paper DOIs (from PubMed IDs) and titles to a catalog")
    p.add_argument("--catalog", required=True)
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_papers)
    p = sub.add_parser("export", help="a checked catalog as a readable database: links, paper, files, findings")
    p.add_argument("--catalog", required=True, help="output of dedup")
    p.add_argument("--source", help="only this source, e.g. GWH")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_export)
    p.add_argument("--notes", default=str(ROOT / "data" / "external_genomes_conversion_notes.tsv"),
                   help="hand-kept findings from checking downloaded files")

    p = sub.add_parser("figshare-inventory", help="every figshare item found, and whether it shares a genome assembly")
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--interval", type=float, default=2.0)
    p.add_argument("--offline", action="store_true", help="use only cached answers; list unfetched items as not read")
    p.add_argument("--crossref-cache", help="look up paper titles in Crossref, caching answers here")
    p.set_defaults(func=cmd_figshare_inventory)
    p = sub.add_parser("fetch")
    p.add_argument("--catalog", required=True)
    p.add_argument("--id", action="append", help="catalog_id of a row to download (repeatable)")
    p.add_argument("--candidates", action="store_true",
                   help="download every row whose selection is a candidate (a genome NCBI lacks at chromosome scale)")
    p.add_argument("--workers", type=int, default=1, help="rows downloaded at once (default 1)")
    p.add_argument("--cache", required=True)
    p.add_argument("--store", required=True,
                   help="permanent download store: files are kept read-only under STORE/<source>/<accession>/ "
                        "and never deleted; each transfer's speed is logged in STORE/downloads.tsv")
    p.add_argument("--client-label", default="", help="a name for this machine in the speed log")
    p.set_defaults(func=cmd_fetch)
    p = sub.add_parser("convert")
    p.add_argument("--accession", help="the catalog_id, e.g. FIGSHARE:35275384.1")
    p.add_argument("--genome")
    p.add_argument("--catalog", help="convert catalog rows from the download store instead (with --candidates or --id)")
    p.add_argument("--candidates", action="store_true")
    p.add_argument("--id", action="append")
    p.add_argument("--store", help="the download store that fetch wrote")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--notes", default=str(ROOT / "data" / "external_genomes_conversion_notes.tsv"),
                   help="hand-kept chromosome counts and exclusions found by checking downloaded files")
    p.add_argument("--gff", help="GFF3 or GTF annotation")
    p.add_argument("--protein", help="protein FASTA; proteins are translated from the CDS when it is missing")
    p.add_argument("--source", default="", help="gwh, dnazoo or figshare: chooses how chromosomes are recognised")
    p.add_argument("--chromosome-count", type=int, help="the haploid chromosome number the source states")
    p.add_argument("--organism", default="")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--threads", type=int, default=2)
    p.set_defaults(func=cmd_convert)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
