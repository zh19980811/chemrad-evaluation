"""Supplementary ChemRad benchmark metrics using the archived scoring rules."""

import argparse
from collections import Counter
from typing import Mapping
import json

from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors
from SmilesPE.pretokenizer import atomwise_tokenizer

from evaluate_primary import load, mol

COMMON_ELEMENTS = {"C", "H", "N", "O"}
SECONDARY_ELEMENTS = {"F", "P", "S", "Cl", "Br", "I", "B", "Si", "Se"}
STRUCTURAL = ("Graph", "Atom", "Bond", "Formula", "Stereo")
EXACT = ("Graph Exact", "Stereo Exact", "Chiral Exact", "Cis/trans Exact")


def weighted_jaccard(left: Mapping, right: Mapping, weights: Mapping | None = None) -> float:
    keys = set(left) | set(right)
    if not keys:
        return 1.0
    weights = weights or {}
    numerator = sum(weights.get(key, 1.0) * min(left.get(key, 0), right.get(key, 0)) for key in keys)
    denominator = sum(weights.get(key, 1.0) * max(left.get(key, 0), right.get(key, 0)) for key in keys)
    return float(numerator / denominator) if denominator else 1.0


def element_weight(symbol: str) -> float:
    if symbol in COMMON_ELEMENTS:
        return 1.0
    if symbol in SECONDARY_ELEMENTS:
        return 2.0
    # Metals and other rare elements should not be drowned out by carbon.
    return 3.0


def atom_counts(mol) -> Counter:
    return Counter(atom.GetSymbol() for atom in mol.GetAtoms())


def bond_counts(mol) -> Counter:
    return Counter(str(bond.GetBondType()) for bond in mol.GetBonds())


def graph_score(pred, ref) -> float:
    pred_fp = AllChem.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(pred)
    ref_fp = AllChem.GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(ref)
    return float(DataStructs.TanimotoSimilarity(pred_fp, ref_fp))


def formula_score(pred, ref) -> float:
    return float(rdMolDescriptors.CalcMolFormula(pred) == rdMolDescriptors.CalcMolFormula(ref))


def stereo_signature(mol) -> Counter:
    signature = Counter()
    try:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        centers = Chem.FindMolChiralCenters(
            mol, includeUnassigned=True, useLegacyImplementation=False
        )
        for _, label in centers:
            signature[("atom", label)] += 1
    except (RuntimeError, ValueError):
        # RDKit CIP assignment rejects dative/non-integer-order bonds. The
        # stored chiral tags remain safe to inspect and provide a fallback.
        for atom in mol.GetAtoms():
            tag = str(atom.GetChiralTag())
            if tag != "CHI_UNSPECIFIED":
                signature[("atom_tag", tag)] += 1
    for bond in mol.GetBonds():
        stereo = str(bond.GetStereo())
        if stereo not in {"STEREONONE", "STEREOANY"}:
            signature[("bond", stereo)] += 1
    return signature


def normalize(smiles,graph=False):
 # MolSight evaluate.py canonicalize_smiles: R-group substitution and
 # canonicalization. Keep its nonempty parse-failure string fallback.
 if not isinstance(smiles,str) or not smiles:return '',False
 if graph:smiles=smiles.replace('/','').replace('\\','')
 tokens=atomwise_tokenizer(smiles)
 for j,token in enumerate(tokens):
  if token.startswith('[') and token.endswith(']'):
   symbol=token[1:-1]
   if symbol.startswith('R') and symbol[1:].isdigit():tokens[j]=f'[{symbol[1:]}*]'
   elif Chem.AtomFromSmiles(token) is None:tokens[j]='*'
 smiles=''.join(tokens)
 try:return Chem.CanonSmiles(smiles,useChiral=not graph),True
 except Exception:return smiles,False


def pair(g,p):
 gc,gv=normalize(g);pc,pv=normalize(p)
 gg,ggv=normalize(g,True);pg,pgv=normalize(p,True)
 # Empty gold must never create a false exact hit (Graph uses sentinel in official code).
 exact=int(bool(gc) and gc==pc);graph=int(bool(gg) and gg==pg)
 stereo=any(c in gc for c in ['@','/','\\'])
 chiral='@' in gc;cis='/' in gc or '\\' in gc
 return [graph,exact if stereo else None,exact if chiral else None,exact if cis else None],exact,gv,ggv,pv


def component_scores(pred, ref):
    if ref is None:
        return (None,) * len(STRUCTURAL)
    signature = stereo_signature(ref)
    if pred is None:
        return 0, 0, 0, 0, 0 if signature else None
    if Chem.MolToSmiles(pred, isomericSmiles=True) == Chem.MolToSmiles(ref, isomericSmiles=True):
        return 1, 1, 1, 1, 1 if signature else None

    pa, ra = atom_counts(pred), atom_counts(ref)
    weights = {element: element_weight(element) for element in pa.keys() | ra.keys()}
    return (
        graph_score(pred, ref),
        weighted_jaccard(pa, ra, weights),
        weighted_jaccard(bond_counts(pred), bond_counts(ref)),
        formula_score(pred, ref),
        weighted_jaccard(stereo_signature(pred), signature) if signature else None,
    )


def score(reference, prediction):
    if not reference:
        raise ValueError("The reference manifest is empty.")
    if prediction.keys() - reference.keys():
        raise ValueError("The predictions contain sample IDs outside the reference manifest.")
    sums = dict.fromkeys(STRUCTURAL + EXACT, 0)
    counts = Counter()
    for key, target in reference.items():
        output = prediction.get(key) or ""
        values = component_scores(mol(output), mol(target)) + tuple(pair(target, output)[0])
        for name, value in zip(STRUCTURAL + EXACT, values):
            if value is not None:
                sums[name] += value
                counts[name] += 1

    scores = {
        name: {"score": sums[name] / counts[name] if counts[name] else None,
               "applicable_records": counts[name]}
        for name in sums
    }
    for name in EXACT:
        scores[name]["matches"] = sums[name]
    return {"rdkit": rdBase.rdkitVersion, "records": len(reference), "metrics": scores}


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.error")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("predictions")
    args = parser.parse_args()
    print(json.dumps(score(load(args.reference, "reference_smiles"), load(args.predictions, "prediction")), indent=2))

