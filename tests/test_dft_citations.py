# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

from types import SimpleNamespace

import pytest

from nanoworks.dft_citations import (
    completed_dft_components, read_citation_parts, write_citation_part,
)


def config(**overrides):
    values = dict(Engine='QE', Ground_calc=True, XC_calc='PBE',
                  Pseudo_dir=None, Pseudopotentials=None, Pseudo_family='pseudodojo',
                  Hubbard_U={}, vdW_calc='None')
    values.update(overrides)
    return SimpleNamespace(**values)


def test_fresh_qe_ground():
    assert set(completed_dft_components(config(), 'ground')) == {
        'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-pbe'}


@pytest.mark.parametrize('xc', ['LDA', 'LDA-PW', 'PW'])
def test_qe_lda_is_pw92(xc):
    keys = completed_dft_components(config(XC_calc=xc, Pseudo_family='jth'), 'ground')
    assert 'xc-pw92' in keys and 'jth' in keys and 'xc-pz81' not in keys


@pytest.mark.parametrize('overrides', [dict(Pseudo_dir='/external'),
                                      dict(Pseudopotentials={'Si': 'Si.upf'})])
def test_external_pseudo_not_misattributed(overrides):
    assert 'pseudodojo' not in completed_dft_components(config(**overrides), 'ground')


def test_skipped_ground_no_citations():
    assert completed_dft_components(config(Ground_calc=False), 'ground') == ()


def test_saved_state_postprocessing_no_guessed_xc_or_pseudo():
    assert set(completed_dft_components(config(Ground_calc=False), 'density')) == {
        'nanoworks', 'ase', 'qe'}


def test_gpaw_hybrid_ground():
    assert set(completed_dft_components(config(Engine='GPAW', XC_calc={'name': 'HSE06'}), 'ground')) == {
        'nanoworks', 'ase', 'gpaw', 'xc-hse06'}


@pytest.mark.parametrize('xc', ['LDA', 'libxc:GGA_X_PBE+GGA_C_PBE', 'GLLBSC'])
def test_unmapped_gpaw_xc_not_guessed(xc):
    assert set(completed_dft_components(config(Engine='GPAW', XC_calc=xc), 'ground')) == {
        'nanoworks', 'ase', 'gpaw'}


@pytest.mark.parametrize('engine,hubbard,method', [('QE', {}, 'method-dfpt'),
    ('QE', {'O-2p': 4.0}, 'phonopy'), ('GPAW', {}, 'phonopy')])
def test_phonon_path(engine, hubbard, method):
    expected = {'nanoworks', 'ase', engine.lower(), method}
    if engine == 'QE' and hubbard:
        expected.add('method-dft-u')
    assert set(completed_dft_components(config(Engine=engine, Hubbard_U=hubbard), 'phonon')) == expected


def test_d3_only_new_ground():
    assert 'method-d3' in completed_dft_components(config(vdW_calc='D3'), 'ground')
    assert 'method-d3' not in completed_dft_components(config(vdW_calc='D3'), 'dos')


def test_split_parts_merge_without_stale_data(tmp_path):
    old = tmp_path / 'Citations.bib'
    old.write_text('old data', encoding='utf-8')
    assert read_citation_parts(tmp_path) == ((), ())
    write_citation_part(tmp_path, 'electronic', ['gpaw', 'phonopy', 'gpaw'], ['ground', 'phonon'])
    assert read_citation_parts(tmp_path) == (('gpaw', 'phonopy'), ('ground', 'phonon'))
    write_citation_part(tmp_path, 'optical', ['gpaw', 'ase'], ['optical'])
    assert read_citation_parts(tmp_path) == (('ase', 'gpaw', 'phonopy'), ('ground', 'phonon', 'optical'))
    assert old.read_text(encoding='utf-8') == 'old data'


def test_invalid_stage_group(tmp_path):
    with pytest.raises(ValueError, match='Unknown GPAW citation stage group'):
        write_citation_part(tmp_path, '../other', ['gpaw'])

@pytest.mark.parametrize('engine', ['QE', 'GPAW'])
def test_dft_u_ground_not_reused_state(engine):
    cfg = config(Engine=engine, Hubbard_U={'Ni-3d': 4.0})
    assert 'method-dft-u' in completed_dft_components(cfg, 'ground')
    cfg.Ground_calc = False
    assert completed_dft_components(cfg, 'ground') == ()
    for stage in ('dos', 'band', 'density', 'optical'):
        assert 'method-dft-u' not in completed_dft_components(cfg, stage)


def test_qe_elastic_independent_of_ground():
    cfg = config(Ground_calc=False, Hubbard_U={'Ni-3d': 4.0}, vdW_calc='D3')
    assert set(completed_dft_components(cfg, 'elastic')) == {
        'nanoworks', 'ase', 'qe', 'pseudodojo', 'xc-pbe',
        'thermo_pw', 'method-dft-u', 'method-d3',
    }
    cfg.Pseudo_dir = '/external'
    assert 'pseudodojo' not in completed_dft_components(cfg, 'elastic')


def test_gpaw_elastic_no_thermo_pw():
    cfg = config(Engine='GPAW', Ground_calc=False, Hubbard_U={'Ni-3d': 4.0})
    assert set(completed_dft_components(cfg, 'elastic')) == {
        'nanoworks', 'ase', 'gpaw', 'xc-pbe', 'method-dft-u',
    }
