import logging
import subprocess
import sys


def test_public_api():
    import sygma
    for name in ('Scenario', 'Rule', 'Tree', 'TreeNode', 'ruleset'):
        assert hasattr(sygma, name), name


def test_importing_sygma_does_not_configure_logging():
    """Importing the package, including the script module, must not touch the root logger"""
    code = ("import logging, sygma, sygma.script; "
            "print(len(logging.getLogger().handlers))")
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == '0'
