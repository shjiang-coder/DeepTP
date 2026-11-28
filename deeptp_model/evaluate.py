import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from deeptp.evaluation import evaluate_checkpoint


def main():
    parser = argparse.ArgumentParser(description="Evaluate a DeepTP checkpoint")
    parser.add_argument("--data", required=True)
    parser.add_argument("--split", required=True)
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--partition", choices=["train", "validation", "test"], default="test")
    parser.add_argument("--output", required=True)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--device", default="auto")
    args = parser.parse_args()
    report = evaluate_checkpoint(
        args.data,
        args.split,
        args.checkpoint,
        args.partition,
        args.output,
        batch_size=args.batch_size,
        device_name=args.device,
    )
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

