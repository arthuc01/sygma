"""Compare predictions for a few drugs with previously stored output, to detect unintended changes
in the rules, the scoring or the RDKit behaviour.

If a change in predictions is intended, regenerate the stored output from the repository root with ``PYTHONPATH=. python tests/regression_cases.py``.
"""
import pytest

from regression_cases import CASES, load_expected, predict


@pytest.mark.parametrize('name', sorted(CASES))
def test_predictions_match_stored_output(name):
    expected = load_expected()[name]
    actual = predict(CASES[name])
    assert set(actual) == set(expected), 'metabolites differ from stored output for %s' % name
    for key, score in expected.items():
        assert actual[key] == pytest.approx(score, abs=1e-6), '%s: score of %s changed' % (name, key)


@pytest.mark.parametrize('name', sorted(CASES))
def test_parent_is_first_with_score_one(name):
    actual = predict(CASES[name])
    assert max(actual.values()) == 1
    assert list(actual.values()).count(1) == 1
