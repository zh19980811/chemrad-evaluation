"""Score already extracted SMILES predictions against a fixed manifest."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean

from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator


def load(path, value_column):
    with Path(path).open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        required = {"sample_id", value_column}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected sample_id and {value_column}")
        values = {}
        for row in reader:
            key = row["sample_id"]
            if not key or key in values:
                raise ValueError(f"{path}: missing or duplicate sample ID {key!r}")
            values[key] = row[value_column]
    return values


def mol(raw):
    smiles = (raw or "").strip()
    return Chem.MolFromSmiles(smiles) if smiles else None


def score(reference, prediction):
    if not reference:
        raise ValueError("The reference manifest is empty.")
    if prediction.keys() - reference.keys():
        raise ValueError("The predictions contain sample IDs outside the reference manifest.")

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    valid = exact = 0
    similarities = []
    for key, label in reference.items():
        candidate = mol(prediction.get(key))
        if candidate is None:
            continue
        valid += 1
        target = mol(label)
        if target is None:
            continue
        exact += Chem.MolToSmiles(candidate, isomericSmiles=True) == Chem.MolToSmiles(target, isomericSmiles=True)
        similarities.append(DataStructs.TanimotoSimilarity(generator.GetFingerprint(candidate), generator.GetFingerprint(target)))

    n = len(reference)
    return {
        "rdkit": rdBase.rdkitVersion,
        "records": n,
        "missing_prediction_rows": n - len(prediction),
        "exact_matches": exact,
        "canonical_exact_percent": 100 * exact / n,
        "valid_predictions": valid,
        "validity_percent": 100 * valid / n,
        "tanimoto_pairs": len(similarities),
        "mean_tanimoto": mean(similarities) if similarities else None,
    }


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.error")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("predictions")
    args = parser.parse_args()
    print(json.dumps(score(load(args.reference, "reference_smiles"), load(args.predictions, "prediction")), indent=2))
