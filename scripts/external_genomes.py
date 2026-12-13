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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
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
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=dedup.EXPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dedup.export_row(r) for r in rows)
    print(f"{len(rows)} rows written to {args.out}")


def cmd_fetch(args):
    from external_genomes import fetch
    rows = [r for r in cat.read(args.catalog) if r["catalog_id"] == args.id]
    if len(rows) != 1:
        sys.exit(f"{args.id} is not in {args.catalog} exactly once")
    client = Client(args.cache)
    print(json.dumps(fetch.fetch_row(rows[0], client, args.store, args.client_label), indent=2))


def cmd_convert(args):
    from external_genomes import convert
    report = convert.convert(args.accession, args.genome, args.out_dir, gff=args.gff, protein=args.protein,
                             source=args.source, chromosome_count=args.chromosome_count,
                             organism=args.organism, threads=args.threads)
    print(json.dumps(report, indent=2))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("catalog")
    p.add_argument("--source", choices=["gwh", "dnazoo", "figshare"], required=True)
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
    p = sub.add_parser("figshare-inventory", help="every figshare item found, and whether it shares a genome assembly")
    p.add_argument("--cache", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--interval", type=float, default=2.0)
    p.add_argument("--offline", action="store_true", help="use only cached answers; list unfetched items as not read")
    p.add_argument("--crossref-cache", help="look up paper titles in Crossref, caching answers here")
    p.set_defaults(func=cmd_figshare_inventory)
    p = sub.add_parser("fetch")
    p.add_argument("--catalog", required=True)
    p.add_argument("--id", required=True, help="catalog_id of the row to download")
    p.add_argument("--cache", required=True)
    p.add_argument("--store", required=True,
                   help="permanent download store: files are kept read-only under STORE/<source>/<accession>/ "
                        "and never deleted; each transfer's speed is logged in STORE/downloads.tsv")
    p.add_argument("--client-label", default="", help="a name for this machine in the speed log")
    p.set_defaults(func=cmd_fetch)
    p = sub.add_parser("convert")
    p.add_argument("--accession", required=True, help="the catalog_id, e.g. FIGSHARE:35275384.1")
    p.add_argument("--genome", required=True)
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
