"""Score reference-defined isotope, charge, and stereochemical diagnostics."""
import argparse
from collections import Counter
import json

from rdkit import Chem, RDLogger, rdBase

from evaluate_primary import load, mol


def composition(molecule, attribute):
    values = Counter()
    for atom in molecule.GetAtoms():
        value = atom.GetIsotope() if attribute == "isotope" else atom.GetFormalCharge()
        if value:
            values[(atom.GetAtomicNum(), value)] += 1
    return values


def canon(molecule):
    return Chem.MolToSmiles(molecule, isomericSmiles=True)


def stripped(molecule, attribute):
    clone = Chem.Mol(molecule)
    if attribute == "isotope":
        for atom in clone.GetAtoms():
            atom.SetIsotope(0)
    else:
        Chem.RemoveStereochemistry(clone)
    return canon(clone)


def has_stereo(molecule):
    return (any(atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in molecule.GetAtoms())
            or any(bond.GetStereo() != Chem.BondStereo.STEREONONE for bond in molecule.GetBonds()))


def score(reference, prediction):
    if not reference:
        raise ValueError("The reference manifest is empty.")
    if prediction.keys() - reference.keys():
        raise ValueError("The predictions contain sample IDs outside the reference manifest.")
    counts = {name: Counter() for name in ("isotope", "charge", "stereo")}
    for key, label in reference.items():
        target = mol(label)
        if target is None:
            continue
        output = mol(prediction.get(key))
        exact = output is not None and canon(output) == canon(target)
        for name, c in counts.items():
            expected = None if name == "stereo" else composition(target, name)
            if not (has_stereo(target) if name == "stereo" else expected):
                continue
            c["applicable_records"] += 1
            c["exact"] += exact
            if output is None:
                c["invalid_prediction"] += 1
                continue
            if name != "stereo":
                c["composition_error"] += composition(output, name) != expected
            if name != "charge":
                c["match_after_removal"] += not exact and stripped(output, name) == stripped(target, name)
    metrics = {}
    for name, c in counts.items():
        n = c["applicable_records"]
        kinds = ["exact", "invalid_prediction"]
        if name != "stereo":
            kinds.append("composition_error")
        if name != "charge":
            kinds.append("match_after_removal")
        metrics[name] = {"applicable_records": n, **{
            kind: {"count": c[kind], "percent": 100 * c[kind] / n if n else None}
            for kind in kinds
        }}
    return {"rdkit": rdBase.rdkitVersion, "records": len(reference), "diagnostics": metrics}


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.error")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("predictions")
    args = parser.parse_args()
    print(json.dumps(score(load(args.reference, "reference_smiles"), load(args.predictions, "prediction")), indent=2))
