from rdkit import Chem

import sygma
from sygma.standardize import clean_parent


def _smiles(mol):
    return Chem.MolToSmiles(mol)


def test_clean_parent_removes_counterion_and_neutralises():
    mol = Chem.MolFromSmiles('[Na+].CC(C)Cc1ccc(cc1)C(C)C(=O)[O-]')
    assert _smiles(clean_parent(mol)) == _smiles(Chem.MolFromSmiles('CC(C)Cc1ccc(cc1)C(C)C(=O)O'))


def test_clean_parent_keeps_largest_fragment_of_mixture():
    mol = Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O.O')
    assert _smiles(clean_parent(mol)) == _smiles(Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O'))


def test_clean_parent_keeps_permanent_charge():
    mol = Chem.MolFromSmiles('C[N+](C)(C)C.[Cl-]')
    assert _smiles(clean_parent(mol)) == 'C[N+](C)(C)C'


def test_clean_parent_does_not_modify_input():
    mol = Chem.MolFromSmiles('[Na+].c1ccccc1C(=O)[O-]')
    before = _smiles(mol)
    clean_parent(mol)
    assert _smiles(mol) == before


def _run(smiles, **kwargs):
    scenario = sygma.Scenario([[sygma.ruleset['phase1'], 1], [sygma.ruleset['phase2'], 0]])
    tree = scenario.run(Chem.MolFromSmiles(smiles), **kwargs)
    tree.calc_scores()
    return sorted(smiles for smiles, score in tree.to_smiles())


def test_salt_form_gives_same_metabolites_as_free_form():
    assert _run('[Na+].c1ccccc1C(=O)[O-]') == _run('c1ccccc1C(=O)O')


def test_standardize_can_be_disabled():
    parent = Chem.MolFromSmiles('[Na+].c1ccccc1C(=O)[O-]')
    scenario = sygma.Scenario([[sygma.ruleset['phase1'], 0], [sygma.ruleset['phase2'], 0]])
    tree = scenario.run(parent, standardize=False)
    assert Chem.MolToSmiles(tree.nodes[tree.parentkey].mol).count('.') >= 1
