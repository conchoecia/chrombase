"""Publish named Chrombase releases and verify them independently of the working builds."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(workflow.snakefile).resolve().parent / "src"))
import database_releases as archive

# Keep the published directory outside Snakemake's disposable outputs. Forcing
# a rule can rerun its validation but cannot unlink a completed release.
localrules: plan_release, publish_release, verify_release, list_releases, plan_prune_releases, prune_releases, plan_delete_release, delete_release, publish_and_prune, pin_release, unpin_release, list_release_pins

rule plan_release:
    input:
        lambda wc: list(archive.sources(config).values())
    run:
        count, total, unknown = archive.plan(config)
        print(f"{count} distinct source paths; {total:,} logical bytes. Up to {unknown:,} bytes "
              "of file content to import before deduplication or filesystem reflinks.", flush=True)

rule publish_release:
    input:
        lambda wc: list(archive.sources(config).values())
    run:
        print(f"Published release: {archive.publish(config)}", flush=True)

rule verify_release:
    run:
        print(f"Verified {archive.verify(config)} release files.", flush=True)

rule list_releases:
    run:
        print("\n".join(archive.releases(config)), flush=True)

rule pin_release:
    run:
        print(archive.change_pin(config, add=True), flush=True)

rule unpin_release:
    run:
        print(archive.change_pin(config, add=False), flush=True)

rule list_release_pins:
    run:
        print(archive.list_pins(config), flush=True)

rule plan_prune_releases:
    run:
        print(archive.retention(config, single=False), flush=True)

rule prune_releases:
    run:
        print(archive.retention(config, single=False, apply=True), flush=True)

rule publish_and_prune:
    input:
        lambda wc: list(archive.sources(config).values())
    run:
        print(f"Published release: {archive.publish(config)}", flush=True)
        print(archive.retention(config, single=False, apply=True), flush=True)

rule plan_delete_release:
    run:
        print(archive.retention(config, single=True), flush=True)

rule delete_release:
    run:
        print(archive.retention(config, single=True, apply=True), flush=True)
