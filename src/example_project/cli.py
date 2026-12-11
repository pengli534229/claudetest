"""Command-line interface."""

import argparse
import sys

from .core import greet, word_count


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="example-project")
    sub = parser.add_subparsers(dest="command", required=True)

    p_greet = sub.add_parser("greet", help="print a greeting")
    p_greet.add_argument("name", nargs="?", default="world")

    p_count = sub.add_parser("count", help="count words read from stdin")
    p_count.add_argument("--top", type=int, default=10)

    args = parser.parse_args(argv)
    if args.command == "greet":
        print(greet(args.name))
    else:
        counts = word_count(sys.stdin.read())
        for word, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[: args.top]:
            print(f"{n}\t{word}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
