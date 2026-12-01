"""Shared definitions for the regression tests; also used to regenerate the stored expected output."""
import json
import os

from rdkit import Chem
from rdkit.Chem import AllChem

import sygma

DATA_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'expected_metabolites.json')

# Parent molecules of different shapes: a carboxylic acid, a purine alkaloid and a chlorinated drug
CASES = {
    'ibuprofen': 'CC(C)Cc1ccc(cc1)C(C)C(=O)O',
    'caffeine': 'Cn1cnc2c1c(=O)n(C)c(=O)n2C',
    'diclofenac': 'OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl',
}


def predict(smiles, phase1=1, phase2=1):
    """Return {inchikey_first_block: score} for all metabolites (including the parent) of a molecule"""
    scenario = sygma.Scenario([[sygma.ruleset['phase1'], phase1], [sygma.ruleset['phase2'], phase2]])
    tree = scenario.run(Chem.MolFromSmiles(smiles))
    tree.calc_scores()
    result = {}
    for entry in tree.to_list():
        key = AllChem.InchiToInchiKey(AllChem.MolToInchi(entry['SyGMa_metabolite']))[:14]
        result[key] = round(entry['SyGMa_score'], 6)
    return result


def load_expected():
    with open(DATA_FILE) as f:
        return json.load(f)


if __name__ == '__main__':
    # Regenerate the stored output, from the repository root: PYTHONPATH=. python tests/regression_cases.py
    # Only do this deliberately, after checking that a change in predictions is intended.
    expected = {name: predict(smiles) for name, smiles in CASES.items()}
    with open(DATA_FILE, 'w') as f:
        json.dump(expected, f, indent=1, sort_keys=True)
        f.write('\n')
    print('Wrote', DATA_FILE)
