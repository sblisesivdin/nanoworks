# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import pytest

from nanoworks.citations import (
    md_citation_components, ml_citation_components,
    publish_simulation_citations,
)


@pytest.mark.parametrize('engine,style,doi,kim', [
    ('ASAP', 'OPENKIM', None, True),
    ('LAMMPS', 'OPENKIM', '10.1016/j.cpc.2021.108171', True),
    ('LAMMPS', 'EAM/ALLOY', '10.1016/j.cpc.2021.108171', False),
    ('LAMMPS', 'TERSOFF', '10.1016/j.cpc.2021.108171', False),
])
def test_md_citations(tmp_path, engine, style, doi, kim):
    publish_simulation_citations(tmp_path, f'mdsolve ({engine})', ['NVT MD'],
                                 md_citation_components(engine, style))
    history = (tmp_path / 'Citations.md').read_text(encoding='utf-8')
    assert ('10.1007/s11837-011-0102-6' in history) == kim
    assert ('https://asap3.readthedocs.io/en/latest/' in history) == (engine == 'ASAP')
    assert ('10.1016/j.cpc.2021.108171' in history) == bool(doi)
    assert history.count('10.1088/1361-648X/aa680e') == 1
    assert history.count('10.1016/j.cocom.2026.e01362') == 1


@pytest.mark.parametrize('model,doi', [
    ('MACE', '10.52202/068431-0830'),
    ('chgnet', '10.1038/s42256-023-00716-3'),
    ('sevennet', '10.1021/acs.jctc.4c00190'),
])
def test_ml_citations(tmp_path, model, doi, capsys):
    components = ml_citation_components(model)
    publish_simulation_citations(tmp_path, 'mlsolve', ['static'], components)
    publish_simulation_citations(tmp_path, 'mlsolve', ['optimize'], components)
    history = (tmp_path / 'Citations.md').read_text(encoding='utf-8')
    assert history.count(doi) == 2
    assert history.count('10.1088/1361-648X/aa680e') == 2
    assert capsys.readouterr().out.count('Please cite') == 2


def test_simulation_citation_error_is_nonfatal(tmp_path, capsys):
    publish_simulation_citations(tmp_path / 'missing', 'mlsolve', ['static'],
                                 ml_citation_components('mace'))
    assert 'Could not write calculation citations' in capsys.readouterr().err
