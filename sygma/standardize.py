from rdkit.Chem.MolStandardize import rdMolStandardize


def clean_parent(mol):
    """
    Prepare a parent molecule for metabolite prediction

    Salts, solvents and other minor components of a mixture are removed by keeping only the largest
    (preferably organic) fragment, and the remaining fragment is neutralised where possible
    (e.g. a carboxylate becomes a carboxylic acid). Permanent charges such as quaternary ammonium are kept.

    :param mol:
        An RDKit molecule, which is not modified
    :return:
        A new RDKit molecule
    """
    mol = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(mol)
    return rdMolStandardize.Uncharger().uncharge(mol)
