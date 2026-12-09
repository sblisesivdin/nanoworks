# SPDX-FileCopyrightText: Sefer Bora Lisesivdin and Beyza Lisesivdin
# SPDX-License-Identifier: MIT
# See LICENSE.md in the project root for license terms.

import sys
import argparse
from importlib import metadata
from pathlib import Path
import os
import shutil
import nanoworks
from nanoworks.pseudos import install_qe_pseudopotentials


def format_qe_pseudo_installation(results):
    """Render a concise user-facing pseudopotential installation report."""
    if next(iter(results.values())).get('family') == 'jth':
        lines = ['Quantum ESPRESSO pseudopotentials are ready.',
                 'Library: JTH 2.0 scalar-relativistic PAW UPF sets', 'Installed sets:']
        for name, result in results.items():
            status = 'already present' if result['skipped'] else 'installed'
            lines.extend([
                f'  {name.upper()}: {status}, {result["count"]} datasets',
                f'    Directory: {result["directory"]}',
                f'    Manifest: {result["manifest"]}',
            ])
        lines.extend([
            "Use Pseudo_family = 'jth'; XC_calc selects PBE or LDA-PW.",
            'JTH does not support SOC or epsilon.x/Yambo optical workflows.',
            'Without Pseudo_family, Nanoworks still uses PseudoDojo NC.',
        ])
        return '\n'.join(lines)
    scalar = results['scalar']
    family_value = str(scalar.get('family', 'pseudodojo')).lower()
    family = (
        'PseudoDojo'
        if family_value == 'pseudodojo'
        else family_value.title()
    )
    xc = str(scalar.get('xc', 'pbe')).upper()
    file_format = str(scalar.get('format', 'upf')).upper()
    accuracy = str(scalar.get('accuracy', 'standard'))

    lines = [
        'Quantum ESPRESSO pseudopotentials are ready.',
        'Library: {} {} norm-conserving {} sets'.format(
            family,
            xc,
            file_format,
        ),
        'Accuracy profile: ' + accuracy,
        'Installed sets:',
    ]

    labels = {
        'scalar': 'Scalar relativistic',
        'full': 'Fully relativistic',
    }
    for name in ('scalar', 'full'):
        result = results[name]
        status = 'already present' if result['skipped'] else 'installed'
        lines.extend([
            '  {}:'.format(labels[name]),
            '    Status: {}'.format(status),
            '    Version: {}'.format(result.get('version', 'unknown')),
            '    Files: {}'.format(result.get('count', 'unknown')),
            '    Table: {}'.format(result.get('table', 'unknown')),
            '    Directory: {}'.format(result['directory']),
            '    Manifest: {}'.format(result['manifest']),
        ])

    lines.extend([
        'Default use:',
        '  Scalar-relativistic set: standard Nanoworks QE calculations',
        '  Fully-relativistic set: available for SOC workflows',
        'Next: validate an input with dftsolve --check or '
        'dftconverge --check.',
    ])
    return '\n'.join(lines)


def _installed_version(distribution_name, optional=False):
    """Return an installed distribution version without importing it."""
    try:
        return metadata.version(distribution_name)
    except metadata.PackageNotFoundError:
        suffix = " (optional)" if optional else ""
        return "not installed" + suffix


def print_version_information():
    """Print package versions for both minimal and extended installs."""
    dependencies = (
        ("ASE", "ase", False),
        ("GPAW", "gpaw", True),
        ("Phonopy", "phonopy", True),
        ("ASAP3", "asap3", True),
    )

    print("--------------------------------------------------------------------")
    print("Welcome to Nanoworks!")
    print("Developed for materials research since 2021.")
    print(f"Version: {nanoworks.__version__}")
    print("--------------------------------------------------------------------")
    print("Libraries used:")
    for label, distribution_name, optional in dependencies:
        print(
            f"{label}: "
            f"{_installed_version(distribution_name, optional=optional)}"
        )
    print("--------------------------------------------------------------------")

    examples_path = find_package_folder("examples")
    if examples_path:
        print(f"Examples folder: {examples_path}")
    else:
        print(
            "Could not locate examples folder. "
            "(It may not be included in the installation)"
        )

    docs_path = find_documentation()
    if docs_path is not None:
        print(f"Documentation: {docs_path}")
    else:
        print("Local HTML documentation not found. See https://nanoworks.readthedocs.io/")
    skill_path = find_agent_skill(docs_path)
    if skill_path is not None:
        print(f"Agent skill: {skill_path}")

    print("--------------------------------------------------------------------")
    print("If you do not have examples, run nanoworks --install-examples")
    print("and then continue with each example. Every example has its own README.md")
    print("You can install pseudopotentials for QE with --install-qe-pseudos")

def deploy_examples():
    home_dir = os.path.expanduser("~")
    target_dir = os.path.join(home_dir, ".nanoworks", "examples")
    
    # Check if the directory already exists to prevent overwriting
    if os.path.exists(target_dir):
        print(f"Warning: examples already exist in '{target_dir}'.")
        return True

    print(f"Copying Nanoworks examples to '{target_dir}'...")
    
    try:
        source_dir = find_package_folder("examples")
        if source_dir is None:
            raise FileNotFoundError("Could not locate the installed examples folder.")
        shutil.copytree(source_dir, target_dir)
        print("Success! You can find the examples in the ~/.nanoworks/examples directory.")
    except Exception as e:
        print(f"An error occurred while copying the examples: {e}", file=sys.stderr)
        return False
    return True

def find_package_folder(folder_name):
    """
    Attempts to locate a specific folder associated with the nanoworks package.
    Checks:
    1. Inside the package directory (e.g., site-packages/nanoworks/folder)
    2. Sibling to the package directory (e.g., repo-root/folder)
    3. sys.prefix/share/nanoworks/folder (standard data location)
    """
    package_dir = Path(nanoworks.__file__).parent
    
    # 1. Check inside package (if installed as package data)
    candidate = package_dir / folder_name
    if candidate.exists() and candidate.is_dir():
        return candidate.resolve()
        
    # 2. Check sibling (development/editable mode where folders are at repo root)
    candidate = package_dir.parent / folder_name
    if candidate.exists() and candidate.is_dir():
        return candidate.resolve()
        
    # 3. Check sys.prefix/share (system install)
    candidate = Path(sys.prefix) / "share" / "nanoworks" / folder_name
    if candidate.exists() and candidate.is_dir():
        return candidate.resolve()

    return None

def find_documentation():
    """Locate the installed HTML manual or a rendered development checkout."""
    package_dir = Path(nanoworks.__file__).resolve().parent
    candidates = (
        package_dir / 'docs' / 'index.html',
        package_dir.parent / 'docs' / '_build' / 'html' / 'index.html',
    )
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def find_agent_skill(docs_path=None):
    """Locate the bundled skill or its source in a development checkout."""
    if docs_path is not None:
        candidate = docs_path.parent / 'nanoworks' / 'SKILL.md'
        if candidate.is_file():
            return candidate
    root = Path(nanoworks.__file__).resolve().parent.parent
    # Only fall back to a source checkout, not an unrelated site-packages file.
    if (root / 'pyproject.toml').is_file():
        candidate = root / 'skills' / 'nanoworks' / 'SKILL.md'
        if candidate.is_file():
            return candidate
    return None


def main():
    parser = argparse.ArgumentParser(prog='nanoworks', description='Nanoworks CLI tool')
    parser.add_argument('-v', '--version', action='store_true', help='Show version and detailed library information')
    parser.add_argument('--install-examples', action='store_true', help='Copy example files to ~/.nanoworks/examples')
    parser.add_argument(
    '--install-qe-pseudos',
    action='store_true',
    help=(
        'Install a managed Quantum ESPRESSO '
        'pseudopotential library'
    ),
)
    parser.add_argument(
        '--pseudo-family', choices=('pseudodojo', 'jth'), default='pseudodojo',
        help='Library for --install-qe-pseudos (default: pseudodojo NC; jth installs PBE and LDA-PW PAW)',
    )
    
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    
    args = parser.parse_args()
    if args.pseudo_family != 'pseudodojo' and not args.install_qe_pseudos:
        parser.error('--pseudo-family requires --install-qe-pseudos')

    if args.install_examples:
        sys.exit(0 if deploy_examples() else 1)
    
    if args.install_qe_pseudos:
        print('Installing Quantum ESPRESSO pseudopotentials...')

        try:
            results = install_qe_pseudopotentials(family=args.pseudo_family)
        except (RuntimeError, ValueError, OSError) as exc:
            parser.exit(1, str(exc) + '\n')
        print(format_qe_pseudo_installation(results))

        sys.exit(0)
    
    if args.version:
        print_version_information()
    

if __name__ == "__main__":
    main()
