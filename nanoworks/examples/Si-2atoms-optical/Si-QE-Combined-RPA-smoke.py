# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

Engine = 'QE'  # Choose the calculation engine.
Outdirname = 'Si-QE-combined-RPA-smoke-results'  # Keep the output in this directory.
Ground_calc = True  # Calculate the electronic ground state.
DOS_calc = True  # Calculate the density of electronic states.
Band_calc = True  # Calculate bands along a symmetry path.
Density_calc = True  # Export the electron density.
Optical_calc = True  # Calculate the optical response.
XC_calc = 'PBE'  # Choose the exchange-correlation functional.
Wavefunction_cutoff = 340  # Set the plane-wave basis cutoff (eV).
Ground_kpts_x = 2  # Sample ground state along reciprocal x.
Ground_kpts_y = 2  # Sample ground state along reciprocal y.
Ground_kpts_z = 2  # Sample ground state along reciprocal z.
Ground_num_of_bands = 8  # Include this many electronic bands.
DOS_npoints = 101  # Set the number of DOS energy samples.
Band_path = 'GXWKL'  # Choose the band-structure symmetry path.
Band_npoints = 8  # Sample this many points along the path.
Opt_calc_type = 'RPA'  # Choose RPA or the excitonic BSE method.
Opt_num_of_bands = 8  # Include occupied and empty optical states.
Opt_FD_smearing = 0.05  # Set optical occupation broadening (eV).
Opt_eta = 0.1  # Set optical spectral broadening (eV).
Opt_min_en = 0.0  # Start the photon-energy range (eV).
Opt_max_en = 10.0  # End the photon-energy range (eV).
Opt_num_of_data = 101  # Set the number of photon-energy samples.
