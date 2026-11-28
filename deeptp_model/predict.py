import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from deeptp.inference import predict_fasta


def main():
    parser = argparse.ArgumentParser(description="Predict toxin-peptide probabilities from FASTA")
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--device", default="auto")
    args = parser.parse_args()
    predicted, rejected, threshold = predict_fasta(
        args.checkpoint,
        args.input,
        args.output,
        batch_size=args.batch_size,
        device_name=args.device,
    )
    print(f"predicted={predicted} rejected={rejected} threshold={threshold:.6f}")


if __name__ == "__main__":
    main()

