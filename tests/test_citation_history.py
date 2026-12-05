# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import re

import pytest

from nanoworks.citations import append_citations


def test_repeated_runs_append_repeated_references(tmp_path):
    old = tmp_path / 'Citations.bib'
    old.write_text('old bibliography', encoding='utf-8')
    path = append_citations(tmp_path, 'dftsolve (QE)', ['ground', 'dos'],
                            ['nanoworks', 'qe', 'qe'])
    first = path.read_text(encoding='utf-8')
    assert path.name == 'Citations.md'
    assert re.search(r'^## \d{4}-\d{2}-\d{2}T.* — dftsolve \(QE\): ground, dos$',
                     first, re.MULTILINE)
    assert first.count('https://doi.org/') == 3
    append_citations(tmp_path, 'dftsolve (QE)', ['band'], ['nanoworks', 'qe'])
    text = path.read_text(encoding='utf-8')
    assert text.startswith(first)
    assert text.count('https://doi.org/') == 6
    assert text.count('10.1016/j.cocom.2026.e01362') == 2
    assert 'dftsolve (QE): band' in text
    assert old.read_text(encoding='utf-8') == 'old bibliography'


def test_invalid_component_does_not_change_history(tmp_path):
    path = append_citations(tmp_path, 'dftsolve (GPAW)', ['ground'], ['gpaw'])
    first = path.read_text(encoding='utf-8')
    with pytest.raises(ValueError, match='Unknown citation component'):
        append_citations(tmp_path, 'dftsolve (GPAW)', ['dos'], ['unknown'])
    assert path.read_text(encoding='utf-8') == first
