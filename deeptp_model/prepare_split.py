import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from deeptp.splitting import create_sequence_level_split


def main():
    parser = argparse.ArgumentParser(description="Create a sequence-level leakage-free DeepTP split")
    parser.add_argument("--data", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--conflicts", required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--validation-fraction", type=float, default=0.15)
    parser.add_argument("--test-fraction", type=float, default=0.15)
    parser.add_argument("--conflict-policy", choices=["error", "drop"], default="error")
    args = parser.parse_args()
    audit = create_sequence_level_split(
        args.data,
        args.output,
        args.conflicts,
        seed=args.seed,
        validation_fraction=args.validation_fraction,
        test_fraction=args.test_fraction,
        conflict_policy=args.conflict_policy,
    )
    print(json.dumps(audit, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

