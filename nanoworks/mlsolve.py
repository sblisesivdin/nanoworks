#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.


"""
mlsolve.py: MLFF Solver with MACE, CHGNet and SevenNet Support.

This script performs calculations using machine-learning potentials by only requesting
a geometry file (-g) and a parameter dictionary (-i) from the user.

Supported Models:
  1. MACE (Multi-Atomic Cluster Expansion)
  2. CHGNet (Charge-Informed Graph Neural Network)
  3. SevenNet (Scalable Equivariance Enabled Neural Network)

Requirements:
  - ase, torch, numpy
  - mace-torch (for MACE)
  - chgnet (for CHGNet)
  - sevenn (for SevenNet)

Usage Example:
  python mlsolve.py -g structure.cif -i "{'model': 'mace', 'task': 'optimize', 'fmax': 0.01"

License: MIT
"""

import sys
import argparse
import time
import warnings
import runpy
import nanoworks
from nanoworks.citations import ml_citation_components, publish_simulation_citations
from nanoworks.tableio import DatWriter
import numpy as np
from pathlib import Path
import os

# ASE Libraries
try:
    from ase import Atoms
    from ase.io import read, write
    from ase.parallel import parprint, world
    from ase.optimize import BFGS, FIRE, LBFGS
    from ase.filters import FrechetCellFilter
except ImportError as err:
    print(repr(err))
    sys.exit("Error: ASE (Atomic Simulation Environment) library not found.")

# Suppress warning messages.
warnings.filterwarnings("ignore")

from dataclasses import dataclass, field
from typing import Optional, Dict, List, Any

@dataclass
class MLConfig:
    """Configuration dataclass to hold all ML calculation parameters."""
    model: str = 'mace'
    task: str = 'optimize'
    device: str = 'cpu'
    variant: str = 'medium'
    dtype: str = 'float64'
    organic: bool = False
    dispersion: bool = False
    model_path: Optional[str] = None
    model_name: str = '7net-0'
    eos_scale: Any = (0.94, 1.06)
    eos_points: int = 11
    eos_relax_atoms: bool = True
    eos_fit: str = 'birchmurnaghan'
    elastic_strain: float = 0.005
    elastic_points: int = 5
    elastic_relax_internal: bool = True
    elastic_dimensionality: str = 'auto'
    elastic_normal_axis: str = 'z'
    elastic_reference_stress_tolerance: float = 0.1
    phonon_supercell: Any = (3, 3, 3)
    phonon_delta: float = 0.01
    phonon_path: Optional[str] = None
    phonon_npoints: int = 100
    phonon_mesh: Any = (8, 8, 8)
    phonon_dos_bins: int = 200
    phonon_acoustic: bool = True
    phonon_imaginary_tolerance: float = 0.1
    fmax: float = 0.05
    steps: int = 200
    cell_relax: bool = True
    optimizer: str = 'BFGS'
    trajectory: str = 'out.traj'
    logfile: str = 'mlsolve.log'
    out_file: str = 'optimized.cif'
    bulk_configuration: Any = None
    Outdirname: str = ''

def config_from_file(inputfile, geometryfile):
    """Execute the requested input file afresh and return its MLConfig."""
    input_path = Path(inputfile).resolve()
    original_path = sys.path[:]
    try:
        # Allow imports from the input directory without leaving it on sys.path.
        sys.path.insert(0, str(input_path.parent))
        config_dict = runpy.run_path(str(input_path))
    finally:
        sys.path[:] = original_path
    
    config = MLConfig(**{k: v for k, v in config_dict.items() if k in MLConfig.__dataclass_fields__})
    
    # If there is a CIF input, use it. Otherwise use the bulk configuration provided above.
    if geometryfile is None:
        if config.Outdirname != '':
            struct = config.Outdirname
        else:
            struct = 'results' # All files will get their names from this file
    else:
        struct = Path(geometryfile).stem
        config.bulk_configuration = read(geometryfile, index='-1')
        print("Number of atoms imported from CIF file:"+str(config.bulk_configuration.get_global_number_of_atoms()))

    # Output directory
    if config.Outdirname != '':
        structpath = os.path.join(os.getcwd(), config.Outdirname)
    else:
        structpath = os.path.join(os.getcwd(), struct)

    if not os.path.isdir(structpath):
        os.makedirs(structpath, exist_ok=True)

    # Update file paths in config to be inside the output directory
    config.out_file = os.path.join(structpath, config.out_file)
    config.trajectory = os.path.join(structpath, config.trajectory)
    config.logfile = os.path.join(structpath, config.logfile)

    return struct, config

# -----------------------------------------------------------------------------
# Calculator factory
# -----------------------------------------------------------------------------

def get_ml_calculator(model_type, device='cpu', **kwargs):
    """
    Initializes and returns an ASE calculator for the requested ML model.
    Required libraries are imported lazily.

    Arguments:
        model_type (str): 'mace', 'chgnet' or 'sevennet'.
        device (str): 'cpu', 'cuda', or 'mps'.
        **kwargs: Additional model-specific parameters (e.g., model_path, dtype).
    
    Returns:
        ase.calculator.Calculator: Initialized calculator instance.
    """
    model_type = model_type.lower()
    
    # MACE
    if model_type == 'mace':
        try:
            from mace.calculators import mace_mp, mace_off
            # Variant selection (small, medium, large). Default: medium
            variant = kwargs.get('variant', 'medium')
            # Data type (float32 uses less memory and is usually enough)
            dtype = kwargs.get('dtype', 'float64')
            
            print(f"--> Loading MACE Model ({variant}) - Device: {device}, Type: {dtype}...")
            
            # mace_off: for organic molecules, mace_mp: for inorganic crystals
            if kwargs.get('organic', False):
                return mace_off(model=variant, device=device, default_dtype=dtype)
            else:
                # dispersion=False by default; user may enable it
                dispersion = kwargs.get('dispersion', False)
                return mace_mp(model=variant, device=device, default_dtype=dtype, dispersion=dispersion)
        except ImportError:
            sys.exit("Error: MACE library is not installed. Install with: pip install mace-torch")

    # CHGNet
    elif model_type == 'chgnet':
        try:
            from chgnet.model import CHGNet
            try:
                from chgnet.model import CHGNetCalculator
            except ImportError:
                from chgnet.model.dynamics import CHGNetCalculator
            
            print(f"--> Loading CHGNet Model - Device: {device}...")
            
            model_path = kwargs.get('model_path', None)
            
            if model_path:
                model = CHGNet.from_file(model_path)
            else:
                model = CHGNet.load()
            
            return CHGNetCalculator(model=model, use_device=device)
        except Exception as e:
            sys.exit(f"Error loading CHGNet: {e}\n")

    # SevenNet
    elif model_type == 'sevennet':
        try:
            import torch
            torch.serialization.add_safe_globals([slice]) 
            
            from sevenn.sevennet_calculator import SevenNetCalculator
            
            print(f"--> Loading SevenNet Model - Device: {device}...")
            # Default model: 7net-0
            model_name = kwargs.get('model_name', '7net-0')
            
            return SevenNetCalculator(model=model_name, device=device)
        except ImportError as e:
            sys.exit(f"Error loading SevenNet: {e}")

    else:
        sys.exit(f"Error: Unknown model type '{model_type}'. Supported options: mace, chgnet, sevennet")


def write_static_result(config, struct, natoms, energy, max_force, exit_code):
    """Save the static calculation outcome without additional model evaluations."""
    path = Path(config.out_file).parent / (Path(struct).name + '-ML-STATIC-Result.dat')
    with path.open('w', encoding='utf-8') as stream:
        writer = DatWriter(stream)
        writer.writerow(['Status', 'NanoworksVersion', 'Model', 'Device', 'Atoms',
                         'TotalEnergy(eV)', 'MaxForce(eV/A)'])
        writer.writerow(['success' if exit_code == 0 else 'failed',
                         nanoworks.__version__, config.model.lower(), config.device,
                         natoms, energy if exit_code == 0 else None,
                         max_force if exit_code == 0 else None])
    return path


def get_optimizer(name):
    """Return the requested ASE optimizer, rejecting unsupported names."""
    optimizers = {'BFGS': BFGS, 'FIRE': FIRE, 'LBFGS': LBFGS}
    try:
        return optimizers[name.upper()]
    except (AttributeError, KeyError) as exc:
        raise ValueError(
            f"Unknown optimizer {name!r}. Choose BFGS, FIRE, or LBFGS."
        ) from exc

# -----------------------------------------------------------------------------
# Command-line interface
# -----------------------------------------------------------------------------

# Version
__version__ = nanoworks.__version__

def main():
    t0 = time.time()
    
    parser = argparse.ArgumentParser(
        description="MLSolve: Unified Interface for MACE, CHGNet, and SevenNet",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument('-g', '--geometry', type=str, 
                        help='Path to input geometry file (cif, xyz, poscar, traj etc.)')
    parser.add_argument('-i', '--input', type=str, 
                        help="Path to the python input file defining calculation parameters (e.g. ml_input.py).")
    parser.add_argument("-v", "--version", dest="version", action='store_true', help="Show version information")
    args = parser.parse_args()

    if args.version:
        print(f"nanoworks: mlsolve: version: {nanoworks.__version__}")
        sys.exit(0)

    if not args.geometry or not args.input:
        parser.error("the following arguments are required: -g/--geometry, -i/--input")

    parprint(nanoworks.format_startup_banner('mlsolve'), flush=True)

    struct, config = config_from_file(inputfile=args.input, geometryfile=args.geometry)

    if config.task not in ('static', 'optimize', 'eos', 'elastic', 'phonon'):
        parser.error(f"Unknown task {config.task!r}. Choose static, optimize, eos, elastic, or phonon.")
    if config.task == 'phonon':
        from nanoworks.ml_phonon import run_phonon, validate_phonon
        try:
            validate_phonon(config.bulk_configuration, config)
        except (ValueError, TypeError, KeyError) as exc:
            parser.error(str(exc))
    if config.task == 'elastic':
        from nanoworks.ml_elastic import run_elastic, validate_elastic
        try:
            validate_elastic(config.bulk_configuration, config)
        except (ValueError, TypeError) as exc:
            parser.error(str(exc))
    if config.task == 'eos':
        from nanoworks.ml_eos import run_eos, validate_eos
        try:
            validate_eos(config.bulk_configuration, config)
        except (ValueError, TypeError) as exc:
            parser.error(str(exc))
    optimizer_class = None
    if (config.task == 'optimize' or (config.task == 'eos' and config.eos_relax_atoms)
            or (config.task == 'elastic' and config.elastic_relax_internal)):
        try:
            optimizer_class = get_optimizer(config.optimizer)
        except ValueError as exc:
            parser.error(str(exc))
    
    print("=========================================================")
    print(f"  MLSolve - {time.ctime()}")
    print("=========================================================")
    print(f"  Geometry File   : {args.geometry}")
    print(f"  Model           : {config.model.upper()}")
    print(f"  Task            : {config.task}")
    print(f"  Device          : {config.device}")
    print("=========================================================\n")

    # Report the loaded structure.
    atoms = config.bulk_configuration
    print(f"Structure Loaded: {atoms.get_chemical_formula()}")
    print(f"Number of Atoms: {len(atoms)}")
    print(f"Cell           : {atoms.cell.cellpar().round(3)}\n")


    # Attach the calculator.
    calculator_params = config.__dict__.copy()
    model_type = calculator_params.pop('model')
    device_param = calculator_params.pop('device')

    # Static evaluation handles calculator loading together with energy and
    # forces so a failed model setup also invalidates a previous result.
    if config.task != 'static':
        atoms.calc = get_ml_calculator(
            model_type, device=device_param, **calculator_params
        )

    # Dispatch the selected task.
    exit_code = 0
    if config.task == 'phonon':
        exit_code = run_phonon(atoms, config, struct)
    elif config.task == 'elastic':
        exit_code = run_elastic(atoms, config, struct, optimizer_class)
    elif config.task == 'eos':
        exit_code = run_eos(atoms, config, struct, optimizer_class)
    elif config.task == 'static':
        print("--- Starting Static Calculation ---")
        pe = fmax = None
        try:
            atoms.calc = get_ml_calculator(
                model_type, device=device_param, **calculator_params
            )
            pe = atoms.get_potential_energy()
            forces = atoms.get_forces()
            fmax = np.max(np.linalg.norm(forces, axis=1))
            if not np.isfinite(pe) or not np.isfinite(fmax):
                raise ValueError("Non-finite static energy or force.")
            
            print(f"Potential Energy : {pe:.6f} eV")
            print(f"Max Force        : {fmax:.6f} eV/Å")
            
            # CHGNet-specific output (magnetic moments)
            if config.model == 'chgnet':
                try:
                    mag = atoms.get_magnetic_moments()
                    print(f"Magnetic Moments (first 5 atoms): {mag[:5]}...")
                except Exception as e:
                    print(f"Warning: Could not retrieve magnetic moments: {e}")
        except (Exception, SystemExit) as e:
            print(f"Calculation Error: {e}", file=sys.stderr)
            exit_code = 1

        if world.rank == 0:
            try:
                result_path = write_static_result(config, struct, len(atoms), pe, fmax, exit_code)
                print(f"Static result    : {result_path}")
            except (OSError, ValueError) as exc:
                print(f"Could not write static result: {exc}", file=sys.stderr)
                exit_code = 1

    elif config.task == 'optimize':
        print(f"--- Starting Geometry Optimization ({config.optimizer}) ---")
        print(f"Target fmax: {config.fmax} eV/Å")
        
        # Relaxation target: atomic positions + cell or only positions
        if config.cell_relax:
            print("Info: Relaxing both atomic positions and unit cell (FrechetCellFilter).")
            opt_target = FrechetCellFilter(atoms)
        else:
            print("Info: Relaxing atomic positions only (Fixed cell).")
            opt_target = atoms

        dyn = optimizer_class(opt_target, trajectory=config.trajectory, logfile=config.logfile)

        try:
            converged = dyn.run(fmax=config.fmax, steps=config.steps)
            
            write(config.out_file, atoms)
            if converged:
                print("\nOptimization converged.")
            else:
                exit_code = 3
                print("\nOptimization did not converge within the step limit.")
                print("The final structure is saved for inspection or continuation.")
            print(f"Final Energy : {atoms.get_potential_energy():.6f} eV")
            print(f"Final Cell   : {atoms.cell.cellpar().round(3)}")
            print(f"Output       : {config.out_file}")
            print(f"Trajectory   : {config.trajectory}")
            
        except Exception as e:
            exit_code = 1
            print(f"\nError during optimization: {e}")
            crash_file = str(Path(config.out_file).with_name('crash_dump.cif'))
            try:
                write(crash_file, atoms)
                print(f"Current structure saved to '{crash_file}'.")
            except Exception as save_error:
                print(f"Could not save the current structure: {save_error}")

    if exit_code == 0 and world.rank == 0:
        publish_simulation_citations(
            Path(config.out_file).parent,
            f'mlsolve ({config.model.lower()})', [config.task],
            ml_citation_components(config.model),
        )

    elapsed = time.time() - t0
    print(f"\nTotal Time: {elapsed:.2f} seconds")
    print(f"Exit status: {exit_code}")
    return exit_code


if __name__ == "__main__":
    sys.exit(main())
