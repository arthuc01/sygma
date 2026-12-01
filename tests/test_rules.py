"""Sanity checks on the bundled rule files, to catch broken rules or an incompatible RDKit early."""
import pytest
from rdkit.Chem import AllChem

import sygma


def _read_rule_lines(phase):
    """Return (line number, smarts, probability, name) for each rule in a ruleset file"""
    rules = []
    with open(sygma.ruleset[phase]) as f:
        for number, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            assert len(fields) >= 3, 'line %d: expected tab separated smarts, probability and name' % number
            rules.append((number, fields[0], fields[1], fields[2]))
    return rules


@pytest.fixture(params=['phase1', 'phase2'])
def phase_rules(request):
    return request.param, _read_rule_lines(request.param)


def test_rulesets_are_not_empty(phase_rules):
    phase, rules = phase_rules
    assert len(rules) > 0, phase


def test_rule_smarts_are_valid(phase_rules):
    phase, rules = phase_rules
    for number, smarts, _, name in rules:
        reaction = AllChem.ReactionFromSmarts(smarts)
        assert reaction is not None, '%s line %d (%s): unparsable reaction SMARTS' % (phase, number, name)
        errors, _ = reaction.Validate()
        assert errors == 0, '%s line %d (%s): reaction SMARTS has %d errors' % (phase, number, name, errors)
        assert reaction.GetNumReactantTemplates() == 1, \
            '%s line %d (%s): expected a single reactant template' % (phase, number, name)


def test_rule_probabilities_are_between_0_and_1(phase_rules):
    phase, rules = phase_rules
    for number, _, probability, name in rules:
        assert 0 < float(probability) <= 1, '%s line %d (%s): probability %s' % (phase, number, name, probability)


def test_rule_names_are_not_empty(phase_rules):
    phase, rules = phase_rules
    for number, _, _, name in rules:
        assert name.strip(), '%s line %d: empty rule name' % (phase, number)


def test_rule_name_always_has_the_same_probability(phase_rules):
    """
    A rule name may be used on several lines (one rule written as multiple SMARTS variants),
    but then all those lines must have the same probability, otherwise scores are ambiguous.
    """
    phase, rules = phase_rules
    probabilities = {}
    for number, _, probability, name in rules:
        previous = probabilities.setdefault(name, float(probability))
        assert previous == float(probability), \
            '%s line %d (%s): probability %s differs from earlier %s' % (phase, number, name, probability, previous)
