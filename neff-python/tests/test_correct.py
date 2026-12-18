"""Donor thresholds apply to the cells used for training."""
import sys
from types import SimpleNamespace

import pandas as pd
import pytest

from neff.cli import build_parser
from neff.correct import cmd_correct


def cohort():
    rows = [('B', 'X', 'C')] * 30 + [('P', 'normal', 'C')] * 5
    rows += [('Q', 'normal', 'C')] * 5 + [('B', 'normal', 'C')] * 5
    obs = pd.DataFrame(rows, columns=['dataset_id', 'disease', 'cell_type'])
    obs['donor_id'] = obs.index.astype(str)
    return obs


def run_correct(obs, monkeypatch, out, *options):
    # Repeat cells to distinguish donor counts from cell counts.
    cells = obs.loc[obs.index.repeat(2)].reset_index(drop=True)
    data = SimpleNamespace(obs=cells, n_obs=len(cells))
    monkeypatch.setitem(sys.modules, 'anndata', SimpleNamespace(read_h5ad=lambda _: data))
    monkeypatch.setitem(sys.modules, 'scvi', None)
    args = build_parser().parse_args([
        'correct', 'cells.h5ad', '--evaluated-source', 'B', '--disease', 'X',
        '--same-protocol-sources', 'P', '--out-dir', str(out), *options])
    with pytest.raises(SystemExit) as exc:
        cmd_correct(args)
    assert not out.exists()
    return exc.value.code


@pytest.mark.parametrize('case, count', [
    ('cell types', '10 affected donors'),
    ('donor cap', '29 affected donors'),
    ('controls', '4 healthy donors'),
    ('absent source', '0 healthy donors'),
])
def test_training_counts(case, count, monkeypatch, tmp_path, capsys):
    obs = cohort()
    options = []
    if case == 'cell types':
        obs.loc[10:29, 'cell_type'] = 'unmatched'
    elif case == 'donor cap':
        options = ['--max-affected-donors', '29']
    elif case == 'controls':
        obs.loc[30, 'cell_type'] = 'unmatched'
    else:
        obs.loc[30:34, 'cell_type'] = 'unmatched'
    assert run_correct(obs, monkeypatch, tmp_path / 'run', *options) == 2
    assert count in capsys.readouterr().out


def test_threshold_and_override(monkeypatch, tmp_path, capsys):
    # Only an eligible run or an explicit override should reach model import.
    obs = cohort()
    for options in [[], ['--max-affected-donors', '10', '--force']]:
        message = run_correct(obs, monkeypatch, tmp_path / 'run', *options)
        assert 'scvi-tools' in str(message)
        text = capsys.readouterr().out
        assert ('OUTSIDE THE CONDITIONS' in text) == bool(options)
        assert ('10 affected donors' if options else '30 affected donors') in text
        assert '5 healthy donors' in text
