# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import runpy
from pathlib import Path

import pytest


def load_builder():
    root = Path(__file__).resolve().parents[1]
    return runpy.run_path(str(root / 'setup.py'))['build_documentation']


def test_build_copies_rendered_tree_and_removes_stale_files(tmp_path, monkeypatch):
    import subprocess

    root = tmp_path / 'checkout'
    (root / 'docs' / 'source').mkdir(parents=True)
    destination = tmp_path / 'build' / 'nanoworks' / 'docs'
    destination.mkdir(parents=True)
    (destination / 'stale.html').write_text('old')
    monkeypatch.setenv('READTHEDOCS_CANONICAL_URL', 'https://example.test/latest/')

    def fake_run(command, *, cwd, env, check):
        assert cwd == root
        assert check
        assert env['NANOWORKS_OFFLINE_DOCS'] == '1'
        assert 'READTHEDOCS_CANONICAL_URL' not in env
        assert Path(command[-2]) == root / 'docs' / 'source'
        site = Path(command[-1])
        site.mkdir()
        for name in ('index.html', 'tutorials.html', 'capabilities.html',
                     'searchindex.js'):
            (site / name).write_text(name)
        (site / 'llms.txt').write_text('# Nanoworks')
        (site / 'nanoworks').mkdir()
        (site / 'nanoworks' / 'SKILL.md').write_text('skill')
        for name in ('_static', '_sources', '_images', '_downloads'):
            (site / name).mkdir()
            (site / name / 'sample').write_text(name)

    monkeypatch.setattr(subprocess, 'run', fake_run)
    load_builder()(root, destination)
    assert (destination / 'index.html').read_text() == 'index.html'
    assert (destination / '_images' / 'sample').is_file()
    assert (destination / '_downloads' / 'sample').is_file()
    assert (destination / 'llms.txt').is_file()
    assert (destination / 'nanoworks' / 'SKILL.md').read_text() == 'skill'
    assert not (destination / 'stale.html').exists()
    assert not (destination / 'doctrees').exists()


def test_missing_pages_do_not_replace_existing_manual(tmp_path, monkeypatch):
    import subprocess

    destination = tmp_path / 'docs'
    destination.mkdir()
    (destination / 'index.html').write_text('old')

    def incomplete_run(command, **kwargs):
        Path(command[-1]).mkdir()

    monkeypatch.setattr(subprocess, 'run', incomplete_run)
    with pytest.raises(RuntimeError, match='Missing documentation build output'):
        load_builder()(tmp_path, destination)
    assert (destination / 'index.html').read_text() == 'old'
