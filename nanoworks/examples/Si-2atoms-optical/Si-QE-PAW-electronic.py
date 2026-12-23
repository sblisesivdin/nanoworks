# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

# Starting values for a QE PAW electronic calculation; check convergence.
Engine = 'QE'
Pseudo_family = 'jth'
Outdirname = 'Si-QE-PAW-results'
Ground_calc = True
DOS_calc = True
Band_calc = True
Wavefunction_cutoff = 500  # eV
Ground_kpts_density = 3.0
