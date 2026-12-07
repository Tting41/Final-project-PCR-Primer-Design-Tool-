"""CLI runner: synthetic example or one external FASTA record, with JSON output."""

import argparse
import json
import random
from pathlib import Path

from primer_design import design_primers


def synthetic_example():
    """Generate reproducible synthetic DNA, not a real gene or PCR simulation."""
    generator = random.Random(635)
    sequence = "".join(
        generator.choice("ACGT") for _ in range(180)
    )
    return f">synthetic_example_not_a_real_gene\n{sequence}\n"


def main():
    """Read arguments, run design, save JSON, and print the selected pairs."""
    parser = argparse.ArgumentParser(
        description="Educational PCR primer-design core."
    )
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--start", type=int, default=61)
    parser.add_argument("--end", type=int, default=120)
    parser.add_argument(
        "--output", type=Path, default=Path("demo_result.json")
    )
    arguments = parser.parse_args()
    try:
        if arguments.fasta is None:
            text = synthetic_example()
        else:
            text = arguments.fasta.read_text(encoding="utf-8-sig")
        result = design_primers(text, arguments.start, arguments.end)
        arguments.output.write_text(
            json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False),
            encoding="utf-8",
        )
    except (OSError, ValueError, TypeError) as error:
        parser.exit(status=2, message=f"Error: {error}\n")
    print(f"Sequence: {result['sequence']['name']}")
    print(f"Length: {result['sequence']['length_bp']} bp")
    print(f"Passing pairs: {result['counts']['pairs']['accepted']}")
    print(f"Displayed pairs: {result['counts']['returned']}")
    for message in result["messages"]:
        print(message)
    for pair in result["pairs"]:
        print(
            f"\nRank {pair['rank']}; "
            f"penalty={pair['total_penalty']:.2f}; "
            f"product={pair['product_length_bp']} bp"
        )
        print("Forward:", pair["forward"]["sequence_5to3"])
        print("Reverse:", pair["reverse"]["sequence_5to3"])
    print(f"\nJSON saved to: {arguments.output.resolve()}")


if __name__ == "__main__":
    main()
