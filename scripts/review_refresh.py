"""Preview a Chrombase assembly refresh and confirm all or selected changes."""

import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from assembly_refresh import confirm, preview, source_spec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    plan = commands.add_parser("plan", help="Write a review table; every change defaults to no.")
    for role in ("current", "candidate"):
        group = plan.add_mutually_exclusive_group(required=True)
        group.add_argument("--" + role, metavar="SNAPSHOT")
        group.add_argument("--" + role + "-tsvs", nargs=2, metavar=("ANNOTATED", "UNANNOTATED"))
        plan.add_argument(
            "--" + role + "-ignore", metavar="FILE", help="Temporary unannotated exclusions for this selection"
        )
    plan.add_argument("--out", required=True, type=Path)
    apply = commands.add_parser("confirm", help="Write a buildable selection from the reviewed plan.")
    apply.add_argument("plan", type=Path)
    group = apply.add_mutually_exclusive_group(required=True)
    group.add_argument("--selected", action="store_true", help="Apply rows marked yes or both.")
    group.add_argument("--all", action="store_true", help="Explicitly approve every proposed change.")
    apply.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        if args.command == "plan":
            rows = preview(
                source_spec(args.current, args.current_tsvs, args.current_ignore),
                source_spec(args.candidate, args.candidate_tsvs, args.candidate_ignore),
                args.out,
            )
            for action, count in sorted(Counter(row["change"] for row in rows).items()):
                print(f"{action}\t{count}")
            print(f"{len(rows)} proposed changes. Review {args.out / 'changes.tsv'}")
        else:
            accepted, total = confirm(args.plan, args.out, args.all)
            print(
                f"Confirmed {accepted} of {total} changes. Set selection_snapshot to {(args.out / 'selection.json').resolve()}"
            )
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
