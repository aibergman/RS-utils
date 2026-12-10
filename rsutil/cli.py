"""
This module provides a command-line interface (CLI) for the rsutil package.
It allows users to process lattice structures, visualize data, create
exchange input files, and perform band structure/DOS analysis through
various command-line arguments and subcommands.

Functions
---------
main()
    Sets up the command-line argument parser and handles the execution of
    different functionalities based on the provided arguments.

Usage
-----
Existing functionality (flags):
    rsutil -S                         # Legacy bulk setup shortcut
    rsutil --lattice --data <data_directory>
    rsutil --clust --data <data_directory>
    rsutil --exchange
    rsutil --export

New subcommand functionality:
    rsutil setup bulk [options]      # Single-run bulk setup
    rsutil setup surface [options]   # Single-run surface setup
    rsutil setup impurity [options]  # Impurity in a converged bulk/surface host
    rsutil bands [options]          # Band structure calculation
    rsutil dos [options]            # DOS calculation
    rsutil moments [options]        # DOS moments analysis
    rsutil projections [options]    # Projected bands
    rsutil complete [options]       # Complete analysis

Flags (existing functionality)
-------------------------------
--setup, -S
    Process lattice.
--lattice, -L
    Run visualizer for lattice input.
--clust, -C
    Run visualizer for clust file.
--exchange, -J
    Create exchange input files.
--export, -E
    Export to UppASD format.
--data
    Directory for data files to be visualized (default: current directory).
"""

from __future__ import annotations

import argparse
import os
import numpy as np
import sys
from pathlib import Path
from .exchange.exchange_map import exchange_map
from .export.uppasd import export_from_files
from .export.lmto47 import export_ctrl
from .core.contracts import Diagnostic, DiagnosticSeverity, ErrorCode, OperationStatus, SetupResult, SetupSpec
from .setup_service import SetupService
from .setup_service import validate_setup_inputs as service_validate_setup_inputs
from .setup_service import validate_setup_parameters as service_validate_setup_parameters
from .setup_validation import write_setup_report


def _make_common_parser():
    """Create common parser for band/DOS subcommands"""
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument(
        "--lattice", default="lattice.nml", help="Lattice file (default: lattice.nml)"
    )
    p.add_argument(
        "--hamiltonian",
        default="rs2txt.dat",
        help="Hamiltonian file (default: rs2txt.dat)",
    )
    p.add_argument(
        "--lattice-format",
        choices=["rs-lmto", "paoflow", "kite"],
        default=None,
        help="Lattice file format (auto-detect if not specified)",
    )
    p.add_argument(
        "--hamiltonian-format",
        choices=["rs-lmto", "paoflow", "kite"],
        default=None,
        help="Hamiltonian file format (auto-detect if not specified)",
    )
    return p


def run_bands_subcommand(args):
    """Run band structure calculation, projections, altermagnetic, or Berry curvature analysis"""
    from .bands import load_lattice, load_hamiltonian, BandStructureCalculator

    print(f"Reading lattice from {args.lattice}...")
    lattice = load_lattice(args.lattice, format=args.lattice_format)

    print(f"Reading Hamiltonian from {args.hamiltonian}...")
    hamiltonian = load_hamiltonian(args.hamiltonian, format=args.hamiltonian_format)

    # Helper function to setup k-path based on mode
    def setup_kpath_from_args(calc, args):
        """Setup k-path based on --kpath-mode and related arguments"""
        kpath_mode = getattr(args, "kpath_mode", "auto")
        
        if kpath_mode == "seekpath":
            print(f"Setting up k-path with seekpath (symprec={args.seekpath_symprec}, distance={args.seekpath_distance})...")
            try:
                kpoints, klabels, kdistances = calc.setup_kpath_seekpath(
                    num_points=args.nk,
                    interactive=False
                )
                return kpoints, klabels, kdistances
            except ImportError:
                print("Warning: seekpath not available, falling back to auto mode")
                return calc.setup_kpath(args.nk)
        
        elif kpath_mode == "custom":
            if not args.custom_path:
                print("Error: --custom-path required with --kpath-mode custom")
                raise ValueError("--custom-path not specified")
            
            from .bands import seekpath_kpath, build_custom_kpath
            
            print(f"Setting up seekpath data for custom path...")
            kpath_data = seekpath_kpath(
                lattice_vectors=lattice.lattice_vectors,
                atomic_positions=lattice.atomic_positions,
                atomic_numbers=lattice.atomic_numbers,
                num_points=args.nk,
                symprec=args.seekpath_symprec,
                reference_distance=args.seekpath_distance
            )
            
            # Show available symmetry points
            print("\nAvailable symmetry points:")
            point_coords = kpath_data['point_coords']
            available_points = sorted(point_coords.keys())
            for point in available_points:
                coords = point_coords[point]
                print(f"  {point:6s}: ({coords[0]:7.4f}, {coords[1]:7.4f}, {coords[2]:7.4f})")
            
            labels = args.custom_path.split('-')
            print(f"\nBuilding custom k-path: {' -> '.join(labels)}")
            kpoints_frac, xvals, xticks, xticklabels, metadata = build_custom_kpath(
                point_coords=kpath_data['point_coords'],
                reciprocal_lattice=kpath_data['reciprocal_lattice'],
                labels_list=labels,
                total_kpoints=args.nk
            )
            
            # keep k-points in fractional coordinates for calculate_bands()
            kpoints = kpoints_frac
            kdistances = xvals
            klabels_list = xticklabels
            
            # Store for later use (export, plotting)
            calc._kpath_data = {
                'metadata': metadata,
                'reciprocal_lattice': kpath_data['reciprocal_lattice'],
                'point_coords': kpath_data['point_coords']
            }
            
            return kpoints, klabels_list, kdistances
        
        elif kpath_mode == "interactive":
            print("Interactive k-path selection mode...")
            try:
                kpoints, klabels, kdistances = calc.setup_kpath_seekpath(
                    num_points=args.nk,
                    interactive=True
                )
                return kpoints, klabels, kdistances
            except ImportError:
                print("Warning: seekpath not available for interactive mode")
                return calc.setup_kpath(args.nk)
        
        else:  # auto mode (default)
            print(f"Generating k-path with {args.nk} points (auto mode)...")
            return calc.setup_kpath(args.nk)

    # Helper function to handle BZ plotting and k-path export
    def handle_kpath_output(args, lattice, kpoints, klabels, kdistances, kpath_data=None):
        """Plot Brillouin zone and export k-path if requested"""
        if args.plot_bz:
            try:
                from .bands import seekpath_kpath, plot_brillouin_zone
                
                # Get BZ data if not provided
                if kpath_data is None:
                    kpath_data = seekpath_kpath(
                        lattice_vectors=lattice.lattice_vectors,
                        atomic_positions=lattice.atomic_positions,
                        atomic_numbers=lattice.atomic_numbers,
                        symprec=args.seekpath_symprec,
                        reference_distance=args.seekpath_distance
                    )
                
                print(f"Plotting Brillouin zone to {args.output_prefix}_bz.png...")
                fig, ax = plot_brillouin_zone(
                    reciprocal_lattice=kpath_data['reciprocal_lattice'],
                    point_coords=kpath_data['point_coords'],
                    label_hs_points=True,
                    label_primes=args.prime_points,
                    figsize=(10, 10)
                )
                fig.savefig(f"{args.output_prefix}_bz.png", dpi=300, bbox_inches='tight')
                print("Brillouin zone plot saved.")
            except ImportError as e:
                print(f"Warning: Could not plot Brillouin zone: {e}")
        
        if args.export_kpath:
            from .bands import export_kpath
            
            print(f"Exporting k-path to {args.export_kpath}...")
            export_kpath(
                filename=args.export_kpath,
                kpath_x=kdistances,
                kpoints_abs=kpoints,
                kpoint_labels=klabels,
                header='x_linearcoord  kx  ky  kz'
            )
            print(f"K-path exported to {args.export_kpath}")

    # Check for altermagnetic analysis
    if args.altermagnetic:
        from .bands.altermagnetic import AltermagneticAnalyzer

        # Initialize band structure calculator with collinear support
        print("Setting up band structure calculator (collinear)...")
        calc = BandStructureCalculator(lattice, hamiltonian, collinear=True)

        kpoints, klabels, kdistances = setup_kpath_from_args(calc, args)

        print("Calculating spin-polarized bands...")
        bands_up, bands_down = calc.calculate_bands_collinear(kpoints)

        # Create altermagnetic analyzer
        print("Running altermagnetic analysis...")
        analyzer = AltermagneticAnalyzer(
            bands_up, bands_down, kpoints, kdistances, fermi_energy=args.fermi_energy
        )

        # Get identification result
        result = analyzer.identify_altermagnetic_bands(
            magnetization_threshold=args.mag_threshold
        )

        # Print summary
        print()
        analyzer.print_altermagnetic_summary()

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        # Generate plots if requested
        if args.plot_splitting:
            output_file = f"{args.output_prefix}_splitting.png"
            print(f"\nPlotting spin splitting map to {output_file}...")
            analyzer.plot_spin_splitting_map(output_file)

        if args.plot_character:
            output_file = f"{args.output_prefix}_character.png"
            print(f"Plotting altermagnetic character to {output_file}...")
            analyzer.plot_altermagnetic_character(output_file)

        # Save band structure plot
        if args.plot_bands:
            output_file = f"{args.output_prefix}_bands.png"
            print(f"Plotting collinear bands to {output_file}...")
            calc.plot_bands_collinear(
                kdistances, bands_up, bands_down, klabels, output_file
            )

        print("\nDone!")

    # Check for Berry curvature analysis
    elif args.berry:
        from .bands.berry_curvature import BerryCurvatureCalculator

        print("Setting up band structure calculator...")
        calc = BandStructureCalculator(lattice, hamiltonian)

        kpoints, klabels, kdistances = setup_kpath_from_args(calc, args)

        print("Calculating band structure with eigenvector storage...")
        energies = calc.calculate_bands(kpoints, store_eigenvectors=True)

        # Use real eigenvectors from Hamiltonian diagonalization (Phase 3)
        eigenvectors = calc.eigenvectors
        print(f"Eigenvector shape: {eigenvectors.shape}")

        # Initialize Berry curvature calculator
        print("Computing Berry curvature...")
        a = lattice.lattice_vectors
        reciprocal_lattice = (
            2 * np.pi * np.linalg.inv(a.T)
        )  # Reciprocal lattice vectors as columns

        berry_calc = BerryCurvatureCalculator(
            energies,
            eigenvectors,
            kpoints,
            reciprocal_lattice,
            fermi_energy=args.fermi_energy,
        )

        # Identify topological bands
        print("\nAnalyzing topological properties...")
        topology = berry_calc.identify_topological_bands(chern_tolerance=args.chern_tol)

        print("\nTopological Band Classification:")
        print(f"  Trivial bands: {topology['trivial_bands']}")
        print(f"  Non-trivial bands: {topology['nontrivial_bands']}")

        # Print band-resolved properties
        if args.num_bands:
            print(
                f"\nBand-Resolved Properties (first {min(args.num_bands, nbands)} bands):"
            )
            berry_calc.print_berry_summary(num_bands=min(args.num_bands, nbands))

        # Calculate Chern numbers for selected bands
        if args.chern_bands:
            print("\nChern Numbers:")
            for band in args.chern_bands:
                if band < nbands:
                    chern = berry_calc.calculate_chern_number(band)
                    print(f"  Band {band}: C = {chern:.4f}")

        # Calculate anomalous Hall conductivity
        if args.ahc:
            print("\nAnomalous Hall Conductivity:")
            for band in range(min(5, nbands)):
                sigma_xy = berry_calc.calculate_anomalous_hall_conductivity(
                    band, temperature=args.temperature
                )
                print(f"  Band {band}: σ_xy = {sigma_xy:.4e} (e²/h)")

        # Calculate orbital magnetization
        if args.orbital_mag:
            print("\nOrbital Magnetization:")
            for band in range(min(5, nbands)):
                m_orb = berry_calc.calculate_orbital_magnetization(
                    band, temperature=args.temperature
                )
                print(f"  Band {band}: M_orb = {m_orb:.4e} μ_B")

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        # Generate plots if requested
        if args.plot_berry:
            band = min(0, args.plot_berry - 1)  # Default to band 0
            output_file = f"{args.output_prefix}_berry_band{band}.png"
            print(f"\nPlotting Berry curvature for band {band} to {output_file}...")
            berry_calc.plot_berry_curvature_map(band, output_file)

        if args.plot_chern:
            output_file = f"{args.output_prefix}_chern.png"
            print(f"Plotting Chern numbers to {output_file}...")
            berry_calc.plot_chern_number_histogram(output_file)

        # Save band structure plot
        if args.plot_bands:
            output_file = f"{args.output_prefix}_bands.png"
            print(f"Plotting band structure to {output_file}...")
            calc.plot_bands(kdistances, energies, klabels, output_file)

        print("\nDone!")

    # Check for spin texture analysis (Phase 4)
    elif args.spin_texture:
        from .bands.spin_texture import SpinTextureCalculator

        print("Setting up band structure calculator with eigenvector storage...")
        calc = BandStructureCalculator(lattice, hamiltonian)

        kpoints, klabels, kdistances = setup_kpath_from_args(calc, args)

        print("Calculating band structure with eigenvector storage...")
        energies = calc.calculate_bands(kpoints, store_eigenvectors=True)

        # Use real eigenvectors from Hamiltonian diagonalization (Phase 4)
        eigenvectors = calc.eigenvectors
        print(f"Eigenvector shape: {eigenvectors.shape}")

        # Initialize spin texture calculator
        print("Computing spin texture...")
        a = lattice.lattice_vectors
        reciprocal_lattice = (
            2 * np.pi * np.linalg.inv(a.T)
        )  # Reciprocal lattice vectors as columns

        spin_calc = SpinTextureCalculator(
            energies,
            eigenvectors,
            kpoints,
            reciprocal_lattice,
            fermi_energy=args.fermi_energy,
        )

        spin_texture = spin_calc.calculate_spin_texture()
        print(f"Spin texture shape: {spin_texture.shape}")
        print(f"Average spin polarization: {np.mean(spin_calc.spin_polarization):.4f}")

        # Analyze specific band if requested
        if args.spin_band is not None:
            band_idx = args.spin_band
            print(f"\nAnalyzing spin texture for band {band_idx}...")

            # Spin-momentum locking
            locking = spin_calc.identify_spin_momentum_locking(
                band_idx, energy_window=0.1
            )
            print(f"  Locking type: {locking['locking_type']}")
            print(f"  Locking strength: {locking['locking_strength']:.3f}")
            print(f"  Dominant spin orientation: {locking['spin_orientation']}")

            # Plot 2D spin texture
            output_file = f"{args.output_prefix}_spin_texture_band{band_idx}.png"
            print(f"Plotting 2D spin texture to {output_file}...")
            spin_calc.plot_spin_texture_2d(
                band_idx,
                component=args.spin_component,
                plane=args.spin_plane,
                output_file=output_file,
            )

            # Plot 3D Fermi surface if requested
            if args.plot_spin_fermi:
                output_file = f"{args.output_prefix}_fermi_spin_band{band_idx}.png"
                print(f"Plotting 3D Fermi surface to {output_file}...")
                spin_calc.plot_fermi_surface_spin_texture(
                    band_idx, output_file=output_file
                )

            # Rashba analysis if requested
            if args.rashba_analysis:
                print(f"\nExtracting Rashba parameters for band {band_idx}...")
                try:
                    rashba_params = spin_calc.extract_rashba_parameters(band_idx)
                    print(f"  αR = {rashba_params['alpha_R']:.4e} eV·Å")
                    print(f"  E0 = {rashba_params['E_0']:.4f} eV")
                    print(f"  Fit quality (R²) = {rashba_params['fit_quality']:.4f}")
                except Exception as e:
                    print(f"  Rashba analysis failed: {e}")

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        print("\nDone!")

    # Check for fat bands visualization (Phase 4)
    elif args.fat_bands:
        from .bands.fat_bands import FatBandsPlotter

        print("Setting up band structure calculator with eigenvector storage...")
        calc = BandStructureCalculator(lattice, hamiltonian)

        kpoints, klabels, kdistances = setup_kpath_from_args(calc, args)

        print("Calculating band structure with eigenvector storage...")
        energies = calc.calculate_bands(kpoints, store_eigenvectors=True)
        eigenvectors = calc.eigenvectors

        # Initialize fat bands plotter
        print("Preparing fat bands visualization...")
        fat_plotter = FatBandsPlotter(
            energies, eigenvectors, kdistances, klabels, fermi_energy=args.fermi_energy
        )

        # Use energy range only if explicitly provided
        energy_range = tuple(args.energy_range) if args.energy_range else None

        # Plot based on type
        if args.fat_type == "spin":
            output_file = f"{args.output_prefix}_fat_bands_spin.png"
            print(f"Plotting spin-resolved fat bands to {output_file}...")
            fat_plotter.plot_spin_resolved_fat_bands(
                energy_range=energy_range, output_file=output_file
            )

        elif args.fat_type == "linewidth" and args.fat_orbitals:
            projections = fat_plotter.calculate_orbital_projections(args.fat_orbitals)
            output_file = f"{args.output_prefix}_fat_bands_orbitals.png"
            print(f"Plotting orbital fat bands (linewidth) to {output_file}...")
            fat_plotter.plot_fat_bands_linewidth(
                projections,
                scale_factor=args.fat_scale,
                energy_range=energy_range,
                output_file=output_file,
                title=f"Fat Bands - Orbitals {args.fat_orbitals}",
            )

        elif args.fat_type == "color" and args.fat_orbitals:
            projections = fat_plotter.calculate_orbital_projections(args.fat_orbitals)
            output_file = f"{args.output_prefix}_fat_bands_orbitals_color.png"
            print(f"Plotting orbital fat bands (color) to {output_file}...")
            fat_plotter.plot_fat_bands_color(
                projections,
                energy_range=energy_range,
                output_file=output_file,
                title=f"Fat Bands - Orbitals {args.fat_orbitals}",
            )

        elif args.fat_orbital_groups:
            import json

            orbital_groups = json.loads(args.fat_orbital_groups)
            output_file = f"{args.output_prefix}_fat_bands_groups.png"
            print(f"Plotting orbital character fat bands to {output_file}...")
            fat_plotter.plot_orbital_character(
                orbital_groups, energy_range=energy_range, output_file=output_file
            )

        else:
            print("Default: Plotting spin-resolved fat bands...")
            output_file = f"{args.output_prefix}_fat_bands_spin.png"
            fat_plotter.plot_spin_resolved_fat_bands(
                energy_range=energy_range, output_file=output_file
            )

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        print("\nDone!")

    # Regular projections or band structure
    elif args.projections:
        # Run projected bands
        from .bands.projections import ProjectedBandCalculator

        print("Setting up projected band structure calculator...")
        # Create calculator with specified spin projection mode
        proj_calc = ProjectedBandCalculator(
            lattice,
            hamiltonian,
            spin_projection_mode=getattr(args, "projections_mode", "expectation"),
        )

        kpoints, klabels, kdistances = setup_kpath_from_args(proj_calc, args)

        print("Calculating projected band structure...")
        band_energies, projections = proj_calc.calculate_projected_bands(kpoints)

        projection_type = args.projection
        output_file = f"{args.output_prefix}_{projection_type}.png"
        print(
            f"Plotting {projection_type} projections (mode: {proj_calc.spin_projection_mode}) to {output_file}..."
        )
        proj_calc.plot_projected_bands(
            kdistances,
            band_energies,
            projections,
            klabels,
            projection_type,
            output_file,
        )

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        print("Done!")
    else:
        # Run regular band structure
        print("Setting up band structure calculator...")
        calc = BandStructureCalculator(lattice, hamiltonian)

        kpoints, klabels, kdistances = setup_kpath_from_args(calc, args)

        print("Calculating band structure...")
        band_energies = calc.calculate_bands(kpoints)

        # Handle BZ plotting and k-path export
        handle_kpath_output(args, lattice, kpoints, klabels, kdistances)

        print(f"Plotting results to {args.output}...")
        calc.plot_bands(kdistances, band_energies, klabels, args.output)

        print("Done!")


def run_dos_subcommand(args):
    """Run DOS calculation or DOS moments analysis"""
    from .bands import load_lattice, load_hamiltonian, FullBZCalculator, DOSCalculator

    if args.moments:
        # Run DOS moments analysis
        from .bands.dos_moments import DOSMomentsCalculator

        lattice = load_lattice(args.lattice, format=args.lattice_format)
        hamiltonian = load_hamiltonian(args.hamiltonian, format=args.hamiltonian_format)
        bz_calc = FullBZCalculator(lattice, hamiltonian)
        dos_calc = DOSCalculator(bz_calc)

        print("Calculating DOS for moments analysis...")
        use_tetrahedron = not getattr(args, "no_tetrahedron", False)

        dos_data = dos_calc.calculate_dos(
            mesh_size=tuple(args.mesh),
            energy_range=tuple(args.energy_range) if args.energy_range else None,
            num_energies=args.num_energies,
            use_symmetry=not args.no_symmetry,
            use_tetrahedron=use_tetrahedron,
            gaussian_smearing=0.1,
        )

        # Perform moments analysis
        moments_calc = DOSMomentsCalculator(
            dos_data["energies"],
            dos_data["total_dos"],
            dos_data.get("orbital_dos"),
            temperature=args.temperature,
        )

        if args.electrons:
            print(f"Finding Fermi level for {args.electrons} electrons...")
            energy_range = tuple(args.energy_range) if args.energy_range else None
            fermi_level = moments_calc.find_fermi_level(args.electrons, energy_range)
            print(f"Fermi level: {fermi_level:.6f} eV")
        else:
            print("Auto-detecting electron count...")
            # Count electrons at zero energy
            total_electrons = moments_calc.total_dos.sum() * (
                moments_calc.energies[1] - moments_calc.energies[0]
            )
            fermi_level = moments_calc.find_fermi_level(total_electrons)
            print(f"Fermi level: {fermi_level:.6f} eV")

        # Calculate moments
        print("\nCalculating DOS moments...")
        moments = moments_calc.calculate_moments(fermi_level)

        # Print results
        print("\nDOS Moments:")
        if "total" in moments:
            print(f"\nTotal DOS:")
            total_moments = moments["total"]
            print(f"  Occupation (electrons):      {total_moments['occupation']:.4f}")
            print(
                f"  Avg Energy (rel to EF):      {total_moments['avg_energy_rel_ef']:.4f} eV"
            )
            print(
                f"  Energy Spread (width):       {total_moments['band_width']:.4f} eV"
            )
            print(
                f"  Band Center:                 {total_moments['band_center']:.4f} eV"
            )

        # Save results
        moments_calc.save_moments(f"{args.output_prefix}_moments.npz")
        print(f"\nResults saved to {args.output_prefix}_moments.npz")
        print("Done!")
    else:
        # Run regular DOS calculation
        lattice = load_lattice(args.lattice, format=args.lattice_format)
        hamiltonian = load_hamiltonian(args.hamiltonian, format=args.hamiltonian_format)
        bz_calc = FullBZCalculator(lattice, hamiltonian)
        dos_calc = DOSCalculator(bz_calc)

        # If electrons are specified, use Fermi level determination
        if args.electrons is not None:
            print(
                f"Calculating DOS with Fermi level determination for {args.electrons} electrons..."
            )
            energy_range_val = tuple(args.energy_range) if args.energy_range else None
            dos_data, moments_calc = dos_calc.calculate_dos_with_moments(
                mesh_size=tuple(args.mesh),
                target_electrons=args.electrons,
                temperature=getattr(args, "temperature", 300.0),
                energy_range=energy_range_val,
                num_energies=args.num_energies,
                use_symmetry=not args.no_symmetry,
                use_tetrahedron=not args.no_tetrahedron,
                gaussian_smearing=getattr(args, "gaussian_smearing", 0.1),
                output_prefix=args.output_prefix,
            )

            fermi_level = moments_calc.fermi_level
            if fermi_level is not None:
                print(f"Fermi level determined: {fermi_level:.6f} eV")
                dos_calc.plot_dos(
                    dos_data,
                    fermi_energy=fermi_level,
                    output_file=f"{args.output_prefix}.png",
                )
            else:
                print("Warning: Could not determine Fermi level")
                dos_calc.plot_dos(
                    dos_data, fermi_energy=0.0, output_file=f"{args.output_prefix}.png"
                )
        else:
            # Simple DOS calculation
            print("Calculating DOS...")
            dos_data = dos_calc.calculate_dos(
                mesh_size=tuple(args.mesh),
                energy_range=tuple(args.energy_range) if args.energy_range else None,
                num_energies=args.num_energies,
                use_symmetry=not args.no_symmetry,
                use_tetrahedron=not args.no_tetrahedron,
                gaussian_smearing=getattr(args, "gaussian_smearing", 0.1),
            )

            fermi_energy = getattr(args, "fermi_energy", 0.0)
            dos_calc.plot_dos(
                dos_data,
                fermi_energy=fermi_energy,
                output_file=f"{args.output_prefix}.png",
            )

        print("Done!")


def create_bands_parser(subparsers):
    """Create bands subcommand parser"""
    parser = subparsers.add_parser(
        "bands",
        parents=[_make_common_parser()],
        help="Calculate band structure and projections",
    )
    parser.add_argument(
        "--nk",
        type=int,
        default=100,
        help="Number of k-points along path (default: 100)",
    )
    parser.add_argument(
        "--output",
        default="band_structure.png",
        help="Output plot file (default: band_structure.png)",
    )
    parser.add_argument(
        "--projections",
        action="store_true",
        help="Calculate projected bands instead of total bands",
    )
    parser.add_argument(
        "--projection",
        choices=["orbital", "site", "spin", "all"],
        default="all",
        help="Type of projection (default: all)",
    )
    parser.add_argument(
        "--projections-mode",
        choices=["expectation", "weight_up", "weight_down", "polarization"],
        default="expectation",
        help=(
            "Spin projection visualization mode (for --projections --projection spin): "
            "expectation: <S_z> in [-0.5,+0.5]; "
            "weight_up: P_up in [0,1]; "
            "weight_down: P_down in [0,1]; "
            "polarization: signed in [-1,+1] (default: expectation)"
        ),
    )
    parser.add_argument(
        "--output-prefix", default="bands", help="Output file prefix (default: bands)"
    )
    parser.add_argument(
        "--energy-range",
        nargs=2,
        type=float,
        help="Y-axis energy range (emin emax) for band plots",
    )
    # Altermagnetic analysis options
    parser.add_argument(
        "--altermagnetic",
        action="store_true",
        help="Analyze altermagnetic materials (spin splitting without net magnetization)",
    )
    parser.add_argument(
        "--mag-threshold",
        type=float,
        default=0.1,
        help="Magnetization threshold for altermagnetic detection (default: 0.1)",
    )
    parser.add_argument(
        "--plot-splitting",
        action="store_true",
        help="Plot spin splitting map in k-space (with --altermagnetic)",
    )
    parser.add_argument(
        "--plot-character",
        action="store_true",
        help="Plot altermagnetic character, magnetization vs splitting (with --altermagnetic)",
    )

    # Berry curvature options
    parser.add_argument(
        "--berry",
        action="store_true",
        help="Calculate Berry curvature and topological properties",
    )
    parser.add_argument(
        "--fermi-energy",
        type=float,
        default=0.0,
        help="Fermi energy in eV (default: 0.0)",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=0.0,
        help="Temperature in K for thermal effects (default: 0.0 K)",
    )
    parser.add_argument(
        "--chern-bands",
        nargs="+",
        type=int,
        help="Band indices for Chern number calculation (space-separated)",
    )
    parser.add_argument(
        "--chern-tol",
        type=float,
        default=0.1,
        help="Tolerance for Chern number quantization (default: 0.1)",
    )
    parser.add_argument(
        "--ahc",
        action="store_true",
        help="Calculate anomalous Hall conductivity for first 5 bands (with --berry)",
    )
    parser.add_argument(
        "--orbital-mag",
        action="store_true",
        help="Calculate orbital magnetization for first 5 bands (with --berry)",
    )
    parser.add_argument(
        "--num-bands", type=int, help="Number of bands to analyze (default: all)"
    )
    parser.add_argument(
        "--plot-berry",
        type=int,
        help="Plot Berry curvature for specified band (with --berry)",
    )
    parser.add_argument(
        "--plot-chern",
        action="store_true",
        help="Plot Chern numbers histogram (with --berry)",
    )
    parser.add_argument(
        "--plot-bands",
        action="store_true",
        help="Plot band structure (with --altermagnetic or --berry)",
    )

    # Advanced K-path options (seekpath, custom paths, prime convention)
    parser.add_argument(
        "--kpath-mode",
        choices=["auto", "seekpath", "custom", "interactive"],
        default="auto",
        help=(
            "K-path generation mode: "
            "auto: Simple path from pymatgen (fast); "
            "seekpath: High-symmetry path with explicit points; "
            "custom: User-specified path (requires --custom-path); "
            "interactive: Prompt user to choose (default: auto)"
        ),
    )
    parser.add_argument(
        "--seekpath-symprec",
        type=float,
        default=1e-5,
        help="Symmetry tolerance for seekpath (default: 1e-5)",
    )
    parser.add_argument(
        "--seekpath-distance",
        type=float,
        default=0.025,
        help="Reference distance for seekpath BZ sampling (default: 0.025 Å⁻¹)",
    )
    parser.add_argument(
        "--custom-path",
        type=str,
        help="Custom k-path labels, e.g. 'K-Gamma-K' or 'X-Gamma-X-M' (requires --kpath-mode custom)",
    )
    parser.add_argument(
        "--prime-points",
        action="store_true",
        help="Apply prime convention to k-points (K'=(-K_x,-K_y,K_z); useful for custom paths)",
    )
    parser.add_argument(
        "--stabilize-degenerate",
        choices=["none", "block_average", "pair_cancel"],
        default="block_average",
        help="Stabilization mode for degenerate bands in projections (default: block_average)",
    )
    parser.add_argument(
        "--plot-bz",
        action="store_true",
        help="Plot Brillouin zone polyhedron with high-symmetry points (requires pymatgen)",
    )
    parser.add_argument(
        "--export-kpath",
        type=str,
        help="Export k-path to file for reproducibility (e.g., 'kpath.dat')",
    )

    # Spin texture options (Phase 4)
    parser.add_argument(
        "--spin-texture",
        action="store_true",
        help="Calculate and visualize spin texture",
    )
    parser.add_argument(
        "--spin-band",
        type=int,
        help="Band index for spin texture analysis (with --spin-texture)",
    )
    parser.add_argument(
        "--spin-plane",
        choices=["xy", "xz", "yz"],
        default="xy",
        help="k-space plane for 2D spin texture plot (default: xy)",
    )
    parser.add_argument(
        "--spin-component",
        choices=["x", "y", "z", "magnitude"],
        default="z",
        help="Spin component for coloring (default: z)",
    )
    parser.add_argument(
        "--rashba-analysis",
        action="store_true",
        help="Extract Rashba/Dresselhaus parameters (with --spin-texture)",
    )
    parser.add_argument(
        "--plot-spin-fermi",
        action="store_true",
        help="Plot 3D Fermi surface with spin texture (with --spin-texture)",
    )

    # Fat bands options (Phase 4)
    parser.add_argument(
        "--fat-bands",
        action="store_true",
        help="Plot fat bands showing orbital/spin projections",
    )
    parser.add_argument(
        "--fat-type",
        choices=["linewidth", "color", "spin"],
        default="spin",
        help="Fat bands visualization type (default: spin)",
    )
    parser.add_argument(
        "--fat-orbitals",
        nargs="+",
        type=int,
        help="Orbital indices for fat bands projection",
    )
    parser.add_argument(
        "--fat-orbital-groups",
        type=str,
        help='Orbital groups as JSON string, e.g., \'{"s":[0,9],"p":[1,2,3,10,11,12]}\'',
    )
    parser.add_argument(
        "--fat-scale",
        type=float,
        default=5.0,
        help="Scale factor for fat bands linewidth (default: 5.0)",
    )

    parser.set_defaults(func=run_bands_subcommand)
    return parser


def create_dos_parser(subparsers):
    """Create DOS subcommand parser"""
    parser = subparsers.add_parser(
        "dos",
        parents=[_make_common_parser()],
        help="Calculate density of states or DOS moments",
    )
    parser.add_argument(
        "--mesh",
        nargs=3,
        type=int,
        default=[6, 6, 6],
        help="k-point mesh size (default: 6 6 6)",
    )
    parser.add_argument(
        "--energy-range", nargs=2, type=float, help="Energy range (emin emax)"
    )
    parser.add_argument(
        "--num-energies",
        type=int,
        default=1000,
        help="Number of energy points (default: 1000)",
    )
    parser.add_argument(
        "--fermi-energy",
        type=float,
        default=0.0,
        help="Fermi energy for plots (default: 0.0)",
    )
    parser.add_argument(
        "--electrons",
        type=float,
        help="Number of electrons (auto-determine Fermi level)",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=300.0,
        help="Temperature in K (default: 300.0)",
    )
    parser.add_argument(
        "--no-symmetry", action="store_true", help="Disable symmetry reduction"
    )
    parser.add_argument(
        "--no-tetrahedron",
        action="store_true",
        help="Use Gaussian broadening instead of tetrahedron",
    )
    parser.add_argument(
        "--gaussian-smearing",
        type=float,
        default=0.1,
        help="Gaussian smearing width in eV (default: 0.1)",
    )
    parser.add_argument(
        "--output-prefix", default="dos", help="Output file prefix (default: dos)"
    )
    parser.add_argument(
        "--moments",
        action="store_true",
        help="Calculate DOS moments analysis instead of DOS plot",
    )
    parser.set_defaults(func=run_dos_subcommand)
    return parser


def _print_campaign_diagnostics(diagnostics) -> None:
    for diagnostic in diagnostics:
        stream = sys.stderr if diagnostic.severity is DiagnosticSeverity.ERROR else sys.stdout
        location = f" [{diagnostic.path}]" if diagnostic.path else ""
        print(f"{diagnostic.severity.value.upper()}: {diagnostic.message}{location}", file=stream)


def run_campaign_validate(args):
    """Validate every campaign entry without touching its destination."""

    from .campaign import load_campaign, validate_campaign

    try:
        spec_path = Path(args.spec).resolve()
        campaign = load_campaign(spec_path)
        validation = validate_campaign(campaign, base_dir=spec_path.parent)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    _print_campaign_diagnostics(validation.diagnostics)
    if validation.valid:
        print(f"Campaign '{campaign.name}' is valid ({len(campaign.entries)} entries).")
        return 0
    print(f"Campaign '{campaign.name}' is invalid.", file=sys.stderr)
    return 1


def run_exchange_export_text(args):
    """Render a human-readable view from a structured exchange result JSON."""

    from .results import export_exchange_text, format_exchange_text, ExchangeSet

    try:
        source = Path(args.result).resolve()
        if args.output is None:
            # Keep stdout useful for shell pipelines while retaining exactly
            # the same formatter used by file export.
            result = ExchangeSet.from_json(source.read_text(encoding="utf-8"))
            print(
                format_exchange_text(
                    result,
                    include_dmi=True if args.dmi else None,
                    include_tensor=True if args.tensor else None,
                ),
                end="",
            )
        else:
            output = export_exchange_text(
                source,
                Path(args.output).resolve(),
                include_dmi=True if args.dmi else None,
                include_tensor=True if args.tensor else None,
            )
            print(f"Exchange text export: {output}")
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


def run_campaign_create(args):
    """Generate deterministic setup-owned run directories, without job execution."""

    from .campaign import CampaignGenerator, load_campaign

    try:
        spec_path = Path(args.spec).resolve()
        campaign = load_campaign(spec_path)
        destination = None if args.destination is None else Path(args.destination).resolve()
        index = CampaignGenerator().generate(
            campaign,
            destination,
            base_dir=spec_path.parent,
            collision_policy=args.collision_policy,
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    target_root = (destination or (spec_path.parent / (campaign.destination or f"{campaign.name}-campaign"))).resolve()
    print(f"Campaign '{campaign.name}' generated: {target_root / 'campaign_index.json'}")
    print(f"Entries: {len(index.entries)}")
    return 0


def run_campaign_scaffold(args):
    """Discover RS-LMTO source bundles and write a campaign specification."""

    from .campaign import scaffold_campaign

    try:
        result = scaffold_campaign(
            args.source_root,
            name=args.name,
            output=args.output,
            include=tuple(args.include or ()),
            exclude=tuple(args.exclude or ()),
            dry_run=args.dry_run,
            overwrite=args.overwrite,
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    without_source_cif = result.complete - result.with_source_cif
    print(f"Scaffolded campaign: {result.campaign.name}")
    print()
    print(f"Source root: {args.source_root}")
    print(f"Discovered source bundles:  {result.discovered}")
    print(f"Valid source bundles:       {result.complete}")
    print(f"With source.cif:             {result.with_source_cif}")
    print(f"Without source.cif:          {without_source_cif}")
    if result.ambiguous_cif:
        print("Ambiguous CIF files (not recorded):")
        for relative, files in result.ambiguous_cif:
            print(f"  {relative}/: {', '.join(files)}")
    print()
    action = "would be written" if args.dry_run else "written"
    print(f"Campaign entries {action}: {len(result.campaign.entries)}")
    print(f"Output{' (dry-run)' if args.dry_run else ''}: {args.output}")
    print()
    print("Validation: PASS")
    if args.dry_run:
        print("Dry run: no campaign JSON was written.")
    return 0


def _campaign_resources(values):
    resources = {}
    for value in values or ():
        if "=" not in value:
            raise ValueError(f"resource must use KEY=VALUE syntax: {value!r}")
        key, resource = value.split("=", 1)
        if not key.strip() or not resource.strip():
            raise ValueError(f"resource must use KEY=VALUE syntax: {value!r}")
        resources[key.strip()] = resource.strip()
    return resources


def run_campaign_render_slurm(args):
    """Render transparent Slurm array artifacts; do not submit them."""

    from .campaign import render_slurm_array

    try:
        resources = _campaign_resources(args.resource)
        for key in ("cpus_per_task", "mem", "gpus", "nodes", "ntasks"):
            value = getattr(args, key, None)
            if value is not None:
                resources[key] = value
        result = render_slurm_array(
            Path(args.index).resolve(),
            executable=args.executable,
            launcher=args.launcher,
            arguments=args.arguments or (),
            output_dir=None if args.output_dir is None else Path(args.output_dir).resolve(),
            job_name=args.job_name,
            partition=args.partition,
            account=args.account,
            time_limit=args.time_limit,
            resources=resources,
            environment_preamble=args.env_preamble or (),
            resource_aware=getattr(args, "resource_aware", False),
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Run list: {result.run_list_path}")
    print(f"Slurm script: {result.script_path}")
    print(f"Array size: {result.array_size}")
    print(f"Resource classes: {result.class_count}")
    if result.submit_all_path is not None:
        print(f"Submit all: {result.submit_all_path}")
    if result.resource_plan_path is not None:
        print(f"Resource plan: {result.resource_plan_path}")
    return 0


def run_campaign_status(args):
    """Inspect campaign filesystem evidence without querying a scheduler."""

    from .campaign import status_campaign

    try:
        report = status_campaign(Path(args.index).resolve())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    import json

    if args.output is not None:
        Path(args.output).resolve().write_text(json.dumps(report.to_dict(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if args.json:
        print(json.dumps(report.to_dict(), indent=2, sort_keys=True))
    elif args.output is None:
        print(f"Campaign '{report.campaign_name}' ({report.scheduler_state}; scheduler not queried)")
        print("INDEX\tENTRY_ID\tSTATUS\tRUN_PATH\tEVIDENCE")
        for entry in report.entries:
            print(f"{entry.array_index}\t{entry.entry_id}\t{entry.status}\t{entry.run_path}\t{entry.evidence}")
    return 0


def run_campaign_collect(args):
    """Collect parsed results, retaining failures per campaign entry."""

    from .campaign import collect_campaign

    try:
        result = collect_campaign(
            Path(args.index).resolve(),
            output=None if args.output is None else Path(args.output).resolve(),
            csv_output=None if args.csv is None else Path(args.csv).resolve(),
            jsonl_output=None if args.jsonl is None else Path(args.jsonl).resolve(),
            sidecar_dir=None if args.sidecar_dir is None else Path(args.sidecar_dir).resolve(),
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Aggregate: {result.aggregate_path}")
    print(f"Entries: {len(result.entries)}")
    print(f"Entry failures: {len(result.failures)}")
    return 0


def _non_negative_int(value):
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected a non-negative integer, got {value!r}")
    if number < 0:
        raise argparse.ArgumentTypeError(f"expected a non-negative integer, got {value!r}")
    return number


def run_campaign_exchange_prepare(args):
    """Prepare exchange jobs from successful, parsed, converged parent runs."""

    from .campaign import prepare_exchange_stage

    try:
        result = prepare_exchange_stage(
            Path(args.campaign).resolve(),
            args.destination,
            cutoff=args.cutoff,
            full_pairs=args.full_pairs,
            unique=not args.full_pairs,
            shell_width=args.shell_width,
            soc=args.soc,
            magnetic_axis=(
                None if args.magnetic_axis is None else tuple(args.magnetic_axis)
            ),
            magnetic_reference=args.magnetic_reference,
            max_pairs_per_job=args.max_pairs_per_job,
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Exchange stage manifest: {result.manifest_path}")
    print(f"Parent entries used: {len({item['parent_entry_id'] for item in result.jobs})}")
    print(f"Exchange jobs: {len(result.jobs)}")
    print(f"Skipped parents: {len(result.skipped_parents)}")
    for parent in result.skipped_parents:
        print(f"  SKIPPED {parent['entry_id']} ({parent['name']})")
        for diagnostic in parent.get("diagnostics", ()):
            print(f"    - {diagnostic.get('message', diagnostic)}")
    return 0


def run_campaign_exchange_render_slurm(args):
    """Render exchange-stage Slurm artifacts without submitting them."""

    from .campaign import render_exchange_slurm

    try:
        resources = _campaign_resources(args.resource)
        for key in ("cpus_per_task", "mem", "gpus", "nodes", "ntasks"):
            value = getattr(args, key, None)
            if value is not None:
                resources[key] = value
        result = render_exchange_slurm(
            Path(args.stage).resolve(),
            executable=args.executable,
            launcher=args.launcher,
            arguments=args.arguments or (),
            output_dir=None if args.output_dir is None else Path(args.output_dir).resolve(),
            job_name=args.job_name,
            partition=args.partition,
            account=args.account,
            time_limit=args.time_limit,
            resources=resources,
            environment_preamble=args.env_preamble or (),
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Run list: {result.run_list_path}")
    print(f"Slurm script: {result.script_path}")
    print(f"Array size: {result.array_size}")
    return 0


def run_campaign_exchange_status(args):
    """Inspect exchange-stage filesystem evidence without querying Slurm."""

    from .campaign import status_exchange_stage

    try:
        report = status_exchange_stage(Path(args.stage).resolve())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    import json

    if args.output is not None:
        Path(args.output).resolve().write_text(
            json.dumps(report.to_dict(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    if args.json:
        print(json.dumps(report.to_dict(), indent=2, sort_keys=True))
    elif args.output is None:
        print(f"Exchange stage '{report.stage_id}' ({report.scheduler_state}; scheduler not queried)")
        print("INDEX\tPARENT_ENTRY_ID\tJOB_IDENTITY\tSTATUS\tATOM_PATH\tEVIDENCE")
        for entry in report.entries:
            print(
                f"{entry.array_index}\t{entry.parent_entry_id}\t{entry.job_identity}\t"
                f"{entry.status}\t{entry.atom_path}\t{entry.evidence}"
            )
    return 0


def run_campaign_exchange_collect(args):
    """Collect canonical exchange results for one prepared stage."""

    from .campaign import collect_exchange_stage

    try:
        result = collect_exchange_stage(
            Path(args.stage).resolve(),
            output=None if args.output is None else Path(args.output).resolve(),
            sidecar_dir=None if args.sidecar_dir is None else Path(args.sidecar_dir).resolve(),
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Aggregate: {result.aggregate_path}")
    print(f"Exchange jobs: {len(result.entries)}")
    print(f"Valid results: {len(result.successful)}")
    print(f"Job failures: {len(result.failures)}")
    return 0


def _add_exchange_slurm_options(parser):
    parser.add_argument("--executable", required=True, help="Exchange executable or shell-word command")
    parser.add_argument("--launcher", help="Optional launcher command, for example 'srun --exclusive'")
    parser.add_argument("--argument", dest="arguments", action="append", default=[], help="Static argument passed to the executable (repeatable)")
    parser.add_argument("--output-dir", help="Directory for rendered artifacts (default: stage root)")
    parser.add_argument("--job-name")
    parser.add_argument("--partition")
    parser.add_argument("--account")
    parser.add_argument("--time", dest="time_limit")
    parser.add_argument("--resource", action="append", default=[], metavar="KEY=VALUE", help="Additional #SBATCH resource (repeatable)")
    parser.add_argument("--cpus-per-task", dest="cpus_per_task", type=int)
    parser.add_argument("--mem", "--memory", dest="mem")
    parser.add_argument("--gpus")
    parser.add_argument("--nodes", type=int)
    parser.add_argument("--ntasks", type=int)
    parser.add_argument("--env-preamble", "--environment-preamble", dest="env_preamble", action="append", default=[], help="User-supplied shell environment line (repeatable)")


def create_campaign_parser(subparsers):
    """Create the lightweight campaign command surface."""

    parser = subparsers.add_parser("campaign", help="Validate or generate deterministic HT campaigns")
    commands = parser.add_subparsers(dest="campaign_command", required=True)

    validate = commands.add_parser("validate", help="Validate a campaign specification")
    validate.add_argument("spec", help="Campaign JSON (YAML when PyYAML is installed)")
    validate.set_defaults(func=run_campaign_validate)

    create = commands.add_parser("create", help="Generate setup run directories and a campaign index")
    create.add_argument("spec", help="Campaign JSON (jobs are not executed)")
    create.add_argument("--destination", help="Campaign output directory (default: spec destination or <name>-campaign)")
    create.add_argument(
        "--collision-policy",
        choices=["reuse_if_identical", "error"],
        default="reuse_if_identical",
        help="Existing identical runs are reused; incompatible runs always fail",
    )
    create.set_defaults(func=run_campaign_create)

    scaffold = commands.add_parser("scaffold", help="Build a campaign specification from RS-LMTO source bundles")
    scaffold.add_argument("source_root", help="Root directory to search recursively for input.nml/lattice.nml pairs")
    scaffold.add_argument("--name", required=True, help="Campaign name")
    scaffold.add_argument("--output", required=True, help="Campaign JSON output path")
    scaffold.add_argument(
        "--include",
        action="append",
        default=[],
        metavar="GLOB",
        help="Only include source aliases/relative paths matching GLOB (repeatable)",
    )
    scaffold.add_argument(
        "--exclude",
        action="append",
        default=[],
        metavar="GLOB",
        help="Exclude source aliases/relative paths matching GLOB (repeatable)",
    )
    scaffold.add_argument(
        "--dry-run",
        action="store_true",
        help="Discover and validate without writing the campaign JSON",
    )
    scaffold.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing campaign JSON explicitly",
    )
    scaffold.set_defaults(func=run_campaign_scaffold)


    render = commands.add_parser("render-slurm", aliases=["render"], help="Render a Slurm array script and stable run list")
    render.add_argument("index", help="Campaign directory or campaign_index.json")
    render.add_argument("--executable", required=True, help="Calculation executable or shell-word command")
    render.add_argument("--launcher", help="Optional launcher command, for example 'srun --exclusive'")
    render.add_argument("--argument", dest="arguments", action="append", default=[], help="Static argument passed to the executable (repeatable)")
    render.add_argument("--output-dir", help="Directory for the rendered artifacts (default: campaign root)")
    render.add_argument("--job-name", help="Slurm job name (default: campaign name)")
    render.add_argument("--partition")
    render.add_argument("--account")
    render.add_argument("--time", dest="time_limit")
    render.add_argument("--resource", action="append", default=[], metavar="KEY=VALUE", help="Additional #SBATCH resource (repeatable)")
    render.add_argument("--cpus-per-task", dest="cpus_per_task", type=int, help="SBATCH CPU count")
    render.add_argument("--mem", "--memory", dest="mem", help="SBATCH memory request")
    render.add_argument("--gpus", help="SBATCH GPU request")
    render.add_argument("--nodes", type=int, help="SBATCH node count")
    render.add_argument("--ntasks", type=int, help="SBATCH task count")
    render.add_argument(
        "--resource-aware",
        action="store_true",
        help="Render one Slurm array and run-list per effective resource class",
    )
    render.add_argument("--env-preamble", "--environment-preamble", dest="env_preamble", action="append", default=[], help="User-supplied shell environment line (repeatable)")
    render.set_defaults(func=run_campaign_render_slurm)

    status = commands.add_parser("status", help="Classify campaign entries from local filesystem evidence")
    status.add_argument("index", help="Campaign directory or campaign_index.json")
    status.add_argument("--json", action="store_true", help="Print the machine-readable status report")
    status.add_argument("--output", help="Also write the machine-readable status report to this path")
    status.set_defaults(func=run_campaign_status)

    collect = commands.add_parser("collect", help="Parse and aggregate campaign results")
    collect.add_argument("index", help="Campaign directory or campaign_index.json")
    collect.add_argument("--output", help="Aggregate JSON path (default: campaign_results.json in campaign root)")
    collect.add_argument("--sidecar-dir", help="Structured result sidecar directory (default: collected)")
    collect.add_argument("--csv", help="Optional scalar summary CSV path")
    collect.add_argument("--jsonl", help="Optional per-entry JSONL summary path")
    collect.set_defaults(func=run_campaign_collect)

    exchange = commands.add_parser("exchange", help="Prepare and inspect an explicit campaign exchange stage")
    exchange_commands = exchange.add_subparsers(dest="exchange_command", required=True)

    prepare = exchange_commands.add_parser("prepare", help="Generate exchange Atom_* jobs from eligible parent runs")
    prepare.add_argument("campaign", help="Parent campaign directory or campaign_index.json")
    prepare.add_argument("--cutoff", type=float, default=1.0)
    pair_policy = prepare.add_mutually_exclusive_group()
    pair_policy.add_argument("--full-pairs", dest="full_pairs", action="store_true", default=True, help="Generate the complete conservative pair set (default)")
    pair_policy.add_argument("--unique", dest="full_pairs", action="store_false", help="Request explicitly supported symmetry reduction")
    prepare.add_argument("--shell-width", type=float, default=0.1)
    prepare.add_argument(
        "--max-pairs-per-job",
        "--max-pairs",
        dest="max_pairs_per_job",
        type=_non_negative_int,
        default=0,
        metavar="N",
        help="Split each atom's exchange pairs into jobs of at most N pairs (Atom_1a, Atom_1b, ...); 0 keeps one job per atom (default: 0)",
    )
    prepare.add_argument("--soc", action="store_true", default=None, help="Request SOC; must agree with the parent input")
    prepare.add_argument(
        "--magnetic-reference",
        choices=["unknown", "collinear_fm", "afm", "ferrimagnetic", "noncollinear", "magnetic_space_group"],
        default=None,
        help="Magnetic reference for symmetry reduction (default: collinear_fm; unknown for noncollinear parents)",
    )
    prepare.add_argument("--magnetic-axis", nargs=3, type=float, metavar=("X", "Y", "Z"), help="Global magnetization axis for collinear-FM SOC reduction (default: 0 0 1)")
    prepare.add_argument("--destination", default="exchange-stage", help="Exchange-stage directory (default: exchange-stage under the parent campaign)")
    prepare.set_defaults(func=run_campaign_exchange_prepare)

    render_exchange = exchange_commands.add_parser("render-slurm", aliases=["render"], help="Render a Slurm array for exchange Atom_* jobs")
    render_exchange.add_argument("stage", help="Exchange-stage directory or manifest")
    _add_exchange_slurm_options(render_exchange)
    render_exchange.set_defaults(func=run_campaign_exchange_render_slurm)

    status_exchange = exchange_commands.add_parser("status", help="Classify exchange jobs from local filesystem evidence")
    status_exchange.add_argument("stage", help="Exchange-stage directory or manifest")
    status_exchange.add_argument("--json", action="store_true", help="Print the machine-readable status report")
    status_exchange.add_argument("--output", help="Also write the machine-readable status report to this path")
    status_exchange.set_defaults(func=run_campaign_exchange_status)

    collect_exchange = exchange_commands.add_parser("collect", help="Collect canonical exchange results")
    collect_exchange.add_argument("stage", help="Exchange-stage directory or manifest")
    collect_exchange.add_argument("--output", help="Aggregate JSON path (default: exchange_stage_results.json in stage root)")
    collect_exchange.add_argument("--sidecar-dir", help="Structured result sidecar directory (default: collected)")
    collect_exchange.set_defaults(func=run_campaign_exchange_collect)
    return parser


def run_surface_prepare(args):
    """Prepare an RS-LMTO surface input bundle from a converged bulk run."""
    from .surface import SurfaceSpec, extend_surface, prepare_surface

    try:
        if args.from_surface:
            if args.layers is None:
                raise ValueError("--layers is required when extending an existing surface")
            geometry_overrides = {
                "--hkl": args.hkl,
                "--crystal-sym": args.crystal_sym,
                "--orientation": args.orientation,
                "--align-bond": args.align_bond,
                "--align-bond-to": args.align_bond_to,
                "--n1": args.n1,
                "--n2": args.n2,
                "--n3": args.n3,
                "--rc": args.rc,
                "--empty-sphere-charge": args.empty_sphere_charge,
                "--charge-sigma": args.charge_sigma,
            }
            supplied = [key for key, value in geometry_overrides.items() if value is not None]
            if supplied:
                raise ValueError(
                    "surface extension inherits geometry and charge-seed settings; "
                    "remove these options: " + ", ".join(supplied)
                )
            manifest = extend_surface(
                args.from_surface,
                args.output,
                nlay=args.layers,
                empty_spheres=args.empty_spheres,
                self_steps=args.self_steps,
                mixing_beta=args.mixing_beta,
            )
        else:
            manifest = prepare_surface(
                args.bulk,
                args.output,
                SurfaceSpec(
                    miller=tuple(args.hkl or (0, 0, 1)),
                    nlay=6 if args.layers is None else args.layers,
                    empty_spheres=1 if args.empty_spheres is None else args.empty_spheres,
                    empty_sphere_charge=0.2 if args.empty_sphere_charge is None else args.empty_sphere_charge,
                    charge_sigma=0.5 if args.charge_sigma is None else args.charge_sigma,
                    crystal_sym=args.crystal_sym,
                    orientation=args.orientation or "preserve",
                    align_bond=None if args.align_bond is None else tuple(args.align_bond),
                    align_bond_to=None if args.align_bond_to is None else tuple(args.align_bond_to),
                    n1=32 if args.n1 is None else args.n1,
                    n2=32 if args.n2 is None else args.n2,
                    n3=32 if args.n3 is None else args.n3,
                    rc=100 if args.rc is None else args.rc,
                    self_steps=15 if args.self_steps is None else args.self_steps,
                    mixing_beta=0.01 if args.mixing_beta is None else args.mixing_beta,
                ),
            )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    action = "Expanded" if args.from_surface else "Prepared"
    print(f"{action} surface setup: {args.output}")
    print(f"  Crystal symmetry: {manifest['crystal_sym']}")
    print(f"  Miller normal:    {manifest['miller_reduced']}")
    print(f"  Orientation:      {manifest['orientation']}")
    print(f"  Free layers:      {manifest['nlay']}")
    print(f"  Empty-sphere types: {manifest['empty_spheres']}")
    print(f"  ES initial occupancy: {manifest['empty_sphere_initial_occupancy']:.3f} e/type")
    print(f"  Charge transfer sigma: {manifest['charge_transfer_sigma_layers']:.3f} layers")
    print(f"  ntype:            {manifest['ntype_bulk']} + {manifest['nlay']} = {manifest['ntype_surface']}")
    print(f"  Fixed Fermi level: {manifest['fermi']:.8f}")
    print("  Geometry:         generated by RS-LMTO buildsurf at runtime")
    return 0


def run_impurity_prepare(args):
    """Prepare an embedded impurity calculation from a converged host run."""
    from .impurity import ImpuritySpec, prepare_impurity

    try:
        manifest = prepare_impurity(
            args.host,
            args.output,
            ImpuritySpec(
                xyz=args.xyz,
                scf_radius=args.scf_radius,
                self_steps=args.self_steps,
                mixing_beta=args.mixing_beta,
            ),
        )
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print(f"Prepared impurity setup: {args.output}")
    print(f"  Host type:             {manifest['host_type']}")
    print(f"  Impurity sites:        {manifest['impurity_sites']}")
    print(f"  Grown host sites:      {manifest['grown_host_sites']}")
    print(f"  Self-consistent sites: {manifest['nclu']}")
    print(f"  SCF growth radius:     {manifest['scf_radius_angstrom']:.3f} Å")
    print(f"  Fixed Fermi level:     {manifest['fermi']:.8f}")
    print(f"  Preprocessing:         {manifest['pre_processing']}")
    return 0


def add_bulk_setup_arguments(parser):
    """Add the single-run bulk setup controls to a parser."""
    parser.add_argument("--cluster", choices=["periodic", "free"], default="periodic")
    parser.add_argument("--empty_spheres", action="store_true", help="Enable empty sphere calculations")
    parser.add_argument("--min_empty_radius", type=float, default=1.2)
    parser.add_argument("--max_empty_radius", type=float, default=2.5)
    parser.add_argument("--lmx", type=int, default=2, help="Maximum l-channel used in setup (default: 2)")
    parser.add_argument("--preset", type=str.upper, choices=["KS"])
    parser.add_argument("--rec-method", choices=["block", "chebyshev", "lanczos"], default="block")
    parser.add_argument("--rec-steps", type=int, default=None)
    parser.add_argument("--lattice-dist", type=float, default=0.0)
    parser.add_argument("--basis-dist", type=float, default=0.0)
    parser.add_argument("--alat-scale", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--2d", dest="mode_2d", action="store_true")
    parser.add_argument("--z-iso-factor", type=float, default=None)
    parser.add_argument("--sqs", type=str, default=None)
    parser.add_argument("--sqs-shells", type=int, default=3)
    parser.add_argument("--sqs-steps", type=int, default=5000)
    parser.add_argument("--sqs-seed", type=int, default=None)
    parser.add_argument("--verbose", "-v", action="store_true")
    parser.add_argument("--summary", action="store_true")
    parser.add_argument("--validate", action="store_true")
    parser.add_argument("--json-report", type=str, default=None, metavar="PATH")
    parser.add_argument("--backup", action="store_true")
    parser.add_argument("--in-place", action="store_true")
    parser.add_argument("--supercell", nargs=3, type=int, metavar=("NX", "NY", "NZ"))
    parser.add_argument("--cif", default=None, metavar="FILE", help="Convert this CIF into lattice.nml/input.nml in the current directory, then run setup")
    add_cif_cutoff_arguments(parser)
    parser.add_argument("--rc", type=float, default=50, help="With --cif: cluster radius rc (default: 50)")
    parser.add_argument("--alat", type=float, default=None, help="With --cif: alat in Å (default: length of the first lattice vector of the cell as given in the CIF, before any primitive-cell reduction or supercell)")
    parser.add_argument("--wav", type=float, default=None, help="With --cif: Wigner-Seitz radius wav in Å (omitted if not given)")
    parser.add_argument("--cell", choices=["primitive", "conventional"], default="primitive", help="With --cif: primitive (default, as cif2cell) or the conventional CIF cell")
    parser.add_argument("--template", default=None, help="With --cif: input.nml whose other namelist groups are reused")
    parser.add_argument("--overwrite-source", action="store_true", help="With --cif: replace an existing lattice.nml/input.nml")


def add_surface_setup_arguments(parser):
    """Add bulk-based and existing-surface expansion controls to a parser."""
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--bulk", help="Converged bulk calculation directory")
    sources.add_argument("--from-surface", help="Existing RS-utils surface setup to expand from")
    parser.add_argument("--output", required=True, help="New surface setup directory")
    parser.add_argument("--hkl", nargs="+", type=int, metavar="INDEX", help="Surface normal as H K L; hcp also accepts Miller-Bravais H K I L")
    parser.add_argument("--layers", type=int, help="Number of added surface/interface types (nlay); required when extending")
    parser.add_argument("--empty-spheres", type=int, help="Number of empty-sphere types among the nlay added types")
    parser.add_argument("--empty-sphere-charge", type=float, help="Initial occupancy per empty-sphere type (electrons; default 0.2)")
    parser.add_argument("--charge-sigma", type=float, help="Width of the erf-derived charge-transfer profile in layer spacings (default 0.5)")
    parser.add_argument("--crystal-sym", choices=("fcc", "bcc", "hcp", "file"), help="Override bulk crystal_sym (file requires bulk/lattice.nml)")
    parser.add_argument("--orientation", choices=("preserve", "global-z"), help="Requested orientation convention")
    parser.add_argument("--align-bond", nargs=3, type=float, metavar=("X", "Y", "Z"), help="Source Cartesian in-plane bond vector for a global-z rotation")
    parser.add_argument("--align-bond-to", nargs=3, type=float, metavar=("X", "Y", "Z"), help="Direction in the rotated global XY plane to align --align-bond with")
    parser.add_argument("--n1", type=int, help="Surface input n1 (default: 32)")
    parser.add_argument("--n2", type=int, help="Surface input n2 (default: 32)")
    parser.add_argument("--n3", type=int, help="Surface input n3 (default: 32)")
    parser.add_argument("--rc", type=int, help="Surface radius cutoff rc (default: 100)")
    parser.add_argument("--self-steps", type=int, help="Surface SCF steps (default: 15)")
    parser.add_argument("--mixing-beta", type=float, help="Surface mixing beta (default: 0.01)")


def add_impurity_setup_arguments(parser):
    """Add bulk/surface impurity preparation options."""
    parser.add_argument("--host", required=True, help="Converged bulk or surface calculation directory")
    parser.add_argument("--xyz", required=True, help="Standard XYZ file listing impurity element symbols and positions in Å")
    parser.add_argument("--output", required=True, help="New impurity calculation directory")
    parser.add_argument("--scf-radius", type=float, default=0.0, help="Also make host sites within this radius (Å) self-consistent; default 0 adds no surrounding sites")
    parser.add_argument("--self-steps", type=int, default=100, help="Impurity SCF steps (default: 100)")
    parser.add_argument("--mixing-beta", type=float, default=0.1, help="Impurity mixing beta (default: 0.1)")


def run_cif_convert(args):
    """Convert a CIF file into RS-LMTO lattice.nml/input.nml."""
    from .cif import CifConversionError, convert_cif

    try:
        files, conversion = convert_cif(
            args.cif,
            args.output,
            ct=args.ct,
            ct_neighbors=args.ct_neighbors,
            alat=args.alat,
            supercell=tuple(args.supercell),
            cell=args.cell,
            r2=args.r2,
            rc=args.rc,
            wav=args.wav,
            template=args.template,
            overwrite=args.overwrite,
        )
    except (CifConversionError, FileExistsError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    structure = conversion.structure
    elements = {}
    for site in structure.sites:
        elements[site.element] = elements.get(site.element, 0) + 1
    print(f"Converted {args.cif}")
    print(f"  Atoms:        {len(structure.sites)} ({', '.join(f'{k}{v}' for k, v in elements.items())})")
    print(f"  Space group:  {structure.metadata.get('spacegroup', 'unknown')}")
    print(f"  alat:         {conversion.alat:.6f} Å")
    print(_describe_ct(files))
    for message in conversion.warnings:
        print(f"  WARNING: {message}", file=sys.stderr)
    print(f"  Wrote:        {files.lattice}")
    print(f"                {files.input}")
    print("  Review ct, r2 and the non-structural input.nml groups before running.")
    return 0


def _describe_ct(files):
    """One-line summary of the cutoff written to input.nml."""
    how = "chosen automatically" if files.ct_auto else "given"
    counts = (
        str(files.neighbors_min)
        if files.neighbors_min == files.neighbors_max
        else f"{files.neighbors_min}-{files.neighbors_max}"
    )
    return f"  ct:           {files.ct:.2f} Å ({how}; {counts} atoms per site incl. itself)"


def add_cif_cutoff_arguments(parser):
    """Options shared by ``setup cif`` and ``setup bulk --cif``."""
    parser.add_argument("--ct", type=float, default=None, help="Neighbour cutoff in Å written to ct(:) in input.nml (default: chosen so every atom has --ct-neighbors atoms within it)")
    parser.add_argument("--ct-neighbors", type=int, default=15, metavar="N", help="Atoms per site, itself included, the automatic ct must enclose (default: 15, as for bcc; 19 for fcc)")
    parser.add_argument("--r2", type=float, default=None, help="r2 value (default: ct squared)")


def add_cif_setup_arguments(parser):
    """Add CIF-to-RS-LMTO conversion options."""
    parser.add_argument("cif", help="Input CIF file (ordered structures only)")
    parser.add_argument("--output", "-o", default=".", help="Directory for lattice.nml and input.nml (default: current directory)")
    add_cif_cutoff_arguments(parser)
    parser.add_argument("--rc", type=float, default=50, help="Cluster radius rc (default: 50)")
    parser.add_argument("--alat", type=float, default=None, help="alat in Å (default: length of the first lattice vector of the cell as given in the CIF, before any primitive-cell reduction or supercell)")
    parser.add_argument("--wav", type=float, default=None, help="Wigner-Seitz radius wav in Å (omitted if not given)")
    parser.add_argument("--supercell", type=int, nargs=3, default=[1, 1, 1], metavar=("N1", "N2", "N3"), help="Ordered supercell replication (default: 1 1 1)")
    parser.add_argument("--cell", choices=["primitive", "conventional"], default="primitive", help="primitive (default, as cif2cell) or the conventional CIF cell")
    parser.add_argument("--template", default=None, help="Existing input.nml whose other namelist groups (&self, &control, ...) are reused")
    parser.add_argument("--overwrite", action="store_true", help="Replace existing lattice.nml/input.nml")


def create_setup_parser(subparsers):
    """Add one-off setup workflows; campaign generation remains separate."""
    parser = subparsers.add_parser("setup", help="Set up one bulk, surface, or impurity calculation")
    commands = parser.add_subparsers(dest="setup_command", required=True)

    bulk = commands.add_parser("bulk", help="Set up one bulk calculation from local input files")
    add_bulk_setup_arguments(bulk)
    bulk.set_defaults(func=_run_setup_cli)

    surface = commands.add_parser("surface", help="Prepare a surface from a converged bulk run")
    add_surface_setup_arguments(surface)
    surface.set_defaults(func=run_surface_prepare)

    impurity = commands.add_parser("impurity", help="Prepare an embedded impurity in a converged bulk or surface host")
    add_impurity_setup_arguments(impurity)
    impurity.set_defaults(func=run_impurity_prepare)

    cif = commands.add_parser("cif", help="Convert a CIF file into RS-LMTO lattice.nml and input.nml")
    add_cif_setup_arguments(cif)
    cif.set_defaults(func=run_cif_convert)
    return parser


def run_viz_dos(args):
    """Plot DOS output files from an existing RS-LMTO calculation."""
    try:
        from .viz.plot_dos import plot_dos

        return plot_dos(args)
    except ImportError as exc:
        print(
            "ERROR: DOS plotting requires Matplotlib; install with `pip install 'rsutil[bands]'`",
            file=sys.stderr,
        )
        return 1
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


def _run_viz_plot(module, function, args):
    """Run one Matplotlib plotting command with consistent error reporting."""
    import importlib

    try:
        plot = getattr(importlib.import_module(f".viz.{module}", __package__), function)
        return plot(args)
    except ImportError as exc:
        print(
            f"ERROR: plotting requires Matplotlib ({exc}); install with `pip install 'rsutil[bands]'`",
            file=sys.stderr,
        )
        return 1
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


def run_viz_exchange(args):
    """Plot pair exchange, DMI and damping output tables."""
    return _run_viz_plot("plot_exchange", "plot_exchange", args)


def run_viz_structure(args):
    """Launch the legacy PyVista-based lattice or cluster viewer."""
    try:
        from .viz.rs_visualizer import rs_visualizer
    except ImportError:
        print(
            "ERROR: structure visualization requires PyVista; install with `pip install 'rsutil[visualization]'`",
            file=sys.stderr,
        )
        return 1
    rs_visualizer(args.folder, clust=args.kind == "clust")
    return 0


def create_viz_parser(subparsers):
    """Create commands for plotting existing calculation output and structures."""
    parser = subparsers.add_parser(
        "viz", aliases=["visualize"], help="Plot calculation output or visualize structures"
    )
    commands = parser.add_subparsers(dest="viz_command", required=True)

    from .viz.plot_dos import add_plot_dos_arguments

    dos = commands.add_parser("dos", help="Plot DOS files from a calculation directory")
    add_plot_dos_arguments(dos)
    dos.set_defaults(func=run_viz_dos)

    from .viz.plot_exchange import add_plot_exchange_arguments
    from .viz.plot_exchange_map import add_plot_exchange_map_arguments
    from .viz.plot_exchange_q import add_plot_exchange_q_arguments
    from .viz.plot_exchange_compare import add_plot_exchange_compare_arguments
    from .viz.plot_schematic import add_plot_schematic_arguments
    from .viz.plot_scf import add_plot_scf_arguments
    from .viz.plot_campaign import add_plot_campaign_arguments

    exchange = commands.add_parser(
        "exchange", help="Plot Jij, DMI and pair damping against distance"
    )
    add_plot_exchange_arguments(exchange)
    exchange.set_defaults(func=run_viz_exchange)

    for name, add_arguments, module, function, help_text in (
        ("exchange-map", add_plot_exchange_map_arguments, "plot_exchange_map", "plot_exchange_map",
         "Real-space 2D maps of Jij, Dij and |D/J| around each origin atom"),
        ("exchange-q", add_plot_exchange_q_arguments, "plot_exchange_q", "plot_exchange_q",
         "Lattice Fourier transforms J(q), D(q) and alpha(q) along a high-symmetry path"),
        ("exchange-compare", add_plot_exchange_compare_arguments, "plot_exchange_compare",
         "plot_exchange_compare", "Overlay cumulative J0 and alpha of several exchange calculations"),
        ("schematic", add_plot_schematic_arguments, "plot_schematic", "plot_schematic",
         "Static 3D lattice schematic, with and without exchange paths"),
        ("scf", add_plot_scf_arguments, "plot_scf", "plot_scf",
         "SCF convergence traces of one run, several runs or a whole campaign"),
        ("campaign", add_plot_campaign_arguments, "plot_campaign", "plot_campaign",
         "Campaign monitoring plots: status, overview, runtime, exchange"),
    ):
        command = commands.add_parser(name, help=help_text)
        add_arguments(command)
        command.set_defaults(
            func=lambda args, module=module, function=function: _run_viz_plot(module, function, args)
        )

    for kind, help_text in (
        ("lattice", "Visualize lattice input"),
        ("clust", "Visualize a cluster file"),
    ):
        structure = commands.add_parser(kind, help=help_text)
        structure.add_argument("folder", nargs="?", default=".", help="calculation folder (default: .)")
        structure.set_defaults(func=run_viz_structure, kind=kind)
    return parser


def create_exchange_parser(subparsers):
    """Create the result-level exchange interoperability commands."""

    parser = subparsers.add_parser(
        "exchange",
        help="Export or inspect canonical structured exchange results",
    )
    commands = parser.add_subparsers(dest="exchange_command", required=True)
    export_text = commands.add_parser(
        "export-text",
        help="Export a structured exchange-result JSON as deterministic TSV text",
    )
    export_text.add_argument("result", help="Structured ExchangeSet JSON result")
    export_text.add_argument("--output", help="Output text path (default: stdout)")
    export_text.add_argument(
        "--dmi",
        action="store_true",
        help="Include DMI columns even when no DMI record is populated",
    )
    export_text.add_argument(
        "--tensor",
        action="store_true",
        help="Include anisotropic A-tensor columns even when no tensor is populated",
    )
    export_text.set_defaults(func=run_exchange_export_text)
    return parser


def validate_setup_inputs():
    """
    Validate that required input files exist for --setup workflow.
    
    Returns
    -------
    bool
        True if all required files exist, False otherwise
    """
    required_files = ['lattice.nml', 'input.nml']
    missing_files = []
    
    for filename in required_files:
        if not Path(filename).exists():
            missing_files.append(filename)
    
    if missing_files:
        print(f"ERROR: Required input files not found: {', '.join(missing_files)}", file=sys.stderr)
        print("\nThe --setup workflow requires the following files in the current directory:", file=sys.stderr)
        print("  - lattice.nml   : Lattice structure data (lattice_t namelist)", file=sys.stderr)
        print("  - input.nml     : Atomic positions and parameters (&lattice, &atoms namelists)", file=sys.stderr)
        print("\nPlease ensure these files exist before running --setup.", file=sys.stderr)
        return False
    
    return True


def validate_setup_parameters(min_radius, max_radius, lmx, lattice_dist, basis_dist, alat_scale,
                              mode_2d, z_iso_factor, rec_steps):
    """
    Validate setup parameter ranges.
    
    Parameters
    ----------
    min_radius : float
        Minimum empty sphere radius
    max_radius : float
        Maximum empty sphere radius
    
    Returns
    -------
    bool
        True if parameters are valid, False otherwise
    """
    if min_radius <= 0:
        print(f"ERROR: --min_empty_radius must be positive, got {min_radius}", file=sys.stderr)
        return False
    
    if max_radius <= 0:
        print(f"ERROR: --max_empty_radius must be positive, got {max_radius}", file=sys.stderr)
        return False
    
    if min_radius >= max_radius:
        print(f"ERROR: --min_empty_radius ({min_radius}) must be less than --max_empty_radius ({max_radius})", file=sys.stderr)
        return False
    
    if max_radius > 10.0:
        print(f"WARNING: --max_empty_radius ({max_radius}) is very large. Typical values are 1.5-3.0.", file=sys.stderr)
    
    if min_radius < 0.5:
        print(f"WARNING: --min_empty_radius ({min_radius}) is very small. Typical values are 1.0-1.5.", file=sys.stderr)

    if lmx < 0 or lmx > 3:
        print(f"ERROR: --lmx must be in [0,3], got {lmx}", file=sys.stderr)
        return False

    if lattice_dist < 0:
        print(f"ERROR: --lattice-dist must be >= 0, got {lattice_dist}", file=sys.stderr)
        return False

    if basis_dist < 0:
        print(f"ERROR: --basis-dist must be >= 0, got {basis_dist}", file=sys.stderr)
        return False

    if alat_scale <= 0:
        print(f"ERROR: --alat-scale must be > 0, got {alat_scale}", file=sys.stderr)
        return False

    if z_iso_factor is not None and z_iso_factor <= 0:
        print(f"ERROR: --z-iso-factor must be > 0, got {z_iso_factor}", file=sys.stderr)
        return False

    if z_iso_factor is not None and not mode_2d:
        print("ERROR: --z-iso-factor requires --2d", file=sys.stderr)
        return False

    if rec_steps <= 0:
        print(f"ERROR: --rec-steps must be > 0, got {rec_steps}", file=sys.stderr)
        return False
    
    return True


def validate_sqs_parameters(sqs, sqs_shells, sqs_steps):
    if sqs is None:
        return True
    try:
        parse_sqs_spec(sqs)
    except Exception as exc:
        print(f"ERROR: invalid --sqs specification: {exc}", file=sys.stderr)
        return False
    if sqs_shells < 1:
        print(f"ERROR: --sqs-shells must be >= 1, got {sqs_shells}", file=sys.stderr)
        return False
    if sqs_steps < 0:
        print(f"ERROR: --sqs-steps must be >= 0, got {sqs_steps}", file=sys.stderr)
        return False
    return True


def validate_output_files():
    """
    Validate that output files were created and are readable.
    
    Returns
    -------
    dict
        Dictionary with validation results for each file
    """
    validation_results = {}
    expected_files = ['lattice_new.nml', 'input_new.nml']
    
    for filename in expected_files:
        filepath = Path(filename)
        result = {
            'exists': filepath.exists(),
            'readable': False,
            'size': 0,
            'valid_format': False
        }
        
        if result['exists']:
            result['size'] = filepath.stat().st_size
            try:
                with open(filepath, 'r') as f:
                    content = f.read()
                    result['readable'] = True
                    # Basic format check - should contain namelist markers
                    result['valid_format'] = '&' in content and '/' in content
            except Exception:
                pass
        
        validation_results[filename] = result
    
    return validation_results


def print_validation_report(validation_results):
    """Print validation report for output files."""
    print("\nValidation Report:")
    print("-" * 70)
    
    all_valid = True
    for filename, result in validation_results.items():
        status = "✓ PASS" if result['exists'] and result['readable'] and result['valid_format'] else "✗ FAIL"
        print(f"{status} {filename}")
        
        if not result['exists']:
            print(f"     ERROR: File not created")
            all_valid = False
        elif not result['readable']:
            print(f"     ERROR: File not readable")
            all_valid = False
        elif not result['valid_format']:
            print(f"     WARNING: File may not be valid namelist format")
        else:
            print(f"     Size: {result['size']} bytes")
    
    print("-" * 70)
    if all_valid:
        print("All validation checks passed ✓")
    else:
        print("Some validation checks failed ✗")
    
    return all_valid


def create_backup_files():
    """Create backup copies of input files."""
    input_files = ['lattice.nml', 'input.nml']
    backed_up = []
    
    for filename in input_files:
        if Path(filename).exists():
            backup_path = Path(f"{filename}.bak")
            try:
                import shutil
                shutil.copy2(filename, backup_path)
                backed_up.append(str(backup_path))
            except Exception as e:
                print(f"WARNING: Could not create backup of {filename}: {e}", file=sys.stderr)
    
    if backed_up:
        print(f"Created backups: {', '.join(backed_up)}")
    
    return backed_up


def apply_in_place_updates():
    """Apply in-place updates by renaming _new files to originals."""
    updates = [
        ('lattice_new.nml', 'lattice.nml'),
        ('input_new.nml', 'input.nml')
    ]
    
    updated = []
    for new_file, orig_file in updates:
        if Path(new_file).exists():
            # Create backup first
            if Path(orig_file).exists():
                backup_path = Path(f"{orig_file}.bak")
                try:
                    import shutil
                    shutil.copy2(orig_file, backup_path)
                    print(f"Backup created: {backup_path}")
                except Exception as e:
                    print(f"WARNING: Could not create backup of {orig_file}: {e}", file=sys.stderr)
            
            # Replace original with new
            try:
                import shutil
                shutil.move(new_file, orig_file)
                updated.append(orig_file)
                print(f"Updated: {orig_file}")
            except Exception as e:
                print(f"ERROR: Could not update {orig_file}: {e}", file=sys.stderr)
    
    return updated


def parse_sqs_spec(sqs_spec: str):
    """
    Parse SQS composition spec like "Fe=0.5,Ni=0.3,Co=0.2".

    Returns
    -------
    tuple[list[str], np.ndarray]
        Species labels and normalized concentrations.
    """
    parts = [p.strip() for p in sqs_spec.split(",") if p.strip()]
    if not parts:
        raise ValueError("Empty --sqs specification")

    species = []
    conc = []
    for part in parts:
        if "=" not in part:
            raise ValueError(f"Invalid --sqs token '{part}', expected Label=fraction")
        label, value = [x.strip() for x in part.split("=", 1)]
        if not label:
            raise ValueError(f"Invalid --sqs token '{part}', missing label")
        frac = float(value)
        if frac < 0:
            raise ValueError(f"Invalid --sqs fraction for {label}: {frac} (must be >= 0)")
        species.append(label)
        conc.append(frac)

    conc = np.array(conc, dtype=float)
    s = conc.sum()
    if s <= 0:
        raise ValueError("Sum of --sqs fractions must be > 0")
    conc /= s
    return species, conc


def _allocate_species_counts(concentrations: np.ndarray, n_sites: int):
    """Allocate integer species counts matching target concentrations."""
    raw = concentrations * n_sites
    counts = np.floor(raw).astype(int)
    remainder = n_sites - counts.sum()
    if remainder > 0:
        order = np.argsort(raw - counts)[::-1]
        for i in range(remainder):
            counts[order[i % len(order)]] += 1
    elif remainder < 0:
        order = np.argsort(raw - counts)
        for i in range(-remainder):
            idx = order[i % len(order)]
            if counts[idx] > 0:
                counts[idx] -= 1
    return counts


def _build_shell_pairs(positions: np.ndarray, n_shells: int, distance_tol: float = 1e-5):
    """Build pair lists grouped by increasing distance shells (i<j)."""
    n = positions.shape[0]
    pairs = []
    dists = []
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(positions[i] - positions[j]))
            pairs.append((i, j))
            dists.append(d)

    if not pairs:
        return []

    order = np.argsort(dists)
    shells = []
    current = [pairs[order[0]]]
    dref = dists[order[0]]
    for idx in order[1:]:
        d = dists[idx]
        if abs(d - dref) <= distance_tol:
            current.append(pairs[idx])
        else:
            shells.append(current)
            if len(shells) >= n_shells:
                break
            current = [pairs[idx]]
            dref = d
    if len(shells) < n_shells and current:
        shells.append(current)
    return shells[:n_shells]


def _sqs_objective(assignment: np.ndarray, n_species: int, shells, concentrations: np.ndarray):
    """Simple pair-correlation mismatch objective for unordered pair probabilities."""
    target = np.zeros((n_species, n_species), dtype=float)
    for a in range(n_species):
        for b in range(a, n_species):
            if a == b:
                target[a, b] = concentrations[a] * concentrations[a]
            else:
                target[a, b] = 2.0 * concentrations[a] * concentrations[b]

    total = 0.0
    for shell_pairs in shells:
        obs = np.zeros((n_species, n_species), dtype=float)
        for i, j in shell_pairs:
            a = int(assignment[i])
            b = int(assignment[j])
            if a <= b:
                obs[a, b] += 1.0
            else:
                obs[b, a] += 1.0
        obs /= max(len(shell_pairs), 1)
        diff = obs - target
        total += float(np.sum(diff * diff))
    return total


def build_sqs_assignment(positions: np.ndarray, species: list[str], concentrations: np.ndarray,
                         n_shells: int = 3, n_steps: int = 5000, seed: int | None = None):
    """
    Build a simple SQS-like assignment by MC swaps minimizing pair-shell mismatch.
    """
    n_sites = positions.shape[0]
    n_species = len(species)
    counts = _allocate_species_counts(concentrations, n_sites)
    if counts.sum() != n_sites:
        raise RuntimeError("Internal error: SQS counts do not sum to n_sites")

    rng = np.random.default_rng(seed)
    assignment = np.empty(n_sites, dtype=int)
    start = 0
    for ispec, c in enumerate(counts):
        assignment[start:start + c] = ispec
        start += c
    rng.shuffle(assignment)

    shells = _build_shell_pairs(positions, n_shells=n_shells)
    if not shells:
        raise ValueError("Could not construct SQS pair shells from structure")

    best = assignment.copy()
    best_obj = _sqs_objective(best, n_species, shells, concentrations)
    curr = best.copy()
    curr_obj = best_obj

    for _ in range(max(n_steps, 0)):
        i, j = rng.integers(0, n_sites, size=2)
        if i == j or curr[i] == curr[j]:
            continue
        curr[i], curr[j] = curr[j], curr[i]
        new_obj = _sqs_objective(curr, n_species, shells, concentrations)
        if new_obj <= curr_obj:
            curr_obj = new_obj
            if new_obj < best_obj:
                best_obj = new_obj
                best = curr.copy()
        else:
            curr[i], curr[j] = curr[j], curr[i]

    return best, counts, best_obj


def create_supercell(
    nx, ny, nz,
    lattice_path: str = "lattice.nml",
    input_path: str = "input.nml",
    output_lattice_path: str = "lattice.nml",
    output_input_path: str = "input.nml",
    in_place: bool = True,
    sqs_spec: str | None = None,
    sqs_shells: int = 3,
    sqs_steps: int = 5000,
    sqs_seed: int | None = None,
):
    """
    Create a supercell by repeating the unit cell nx×ny×nz times.
    
    Reads lattice.nml, creates supercell, and writes updated file.
    Coordinates in lattice.nml are Cartesian (normalized, lattice parameter = 1).
    The supercell uses broken symmetry indexing (1..N) for index arrays, expands
    input.nml labels into unique per-atom species, updates ntype/ct accordingly,
    and creates per-species .nml files by copying from the original species files.
    
    Parameters
    ----------
    nx, ny, nz : int
        Repetitions along each lattice vector
        
    Returns
    -------
    bool
        True if successful, False otherwise
    """
    import re
    import shutil
    import numpy as np
    
    print(f"\nCreating {nx}×{ny}×{nz} supercell...")
    
    lattice_file = Path(lattice_path)
    if not lattice_file.exists():
        print("ERROR: lattice.nml not found", file=sys.stderr)
        return False
    
    def set_or_insert_lattice_scalar(text, key, value):
        """Set key in &lattice block, or insert it if missing."""
        block = re.search(r'&lattice\b(.*?)/', text, flags=re.IGNORECASE | re.DOTALL)
        if not block:
            return text
        btxt = block.group(0)
        # Replace existing assignment in lattice block only
        new_btxt, nrep = re.subn(
            rf'(^\s*{key}\s*=\s*).*$',
            rf'\g<1>{value}',
            btxt,
            flags=re.IGNORECASE | re.MULTILINE,
        )
        if nrep == 0:
            # Insert before terminating "/"
            new_btxt = re.sub(r'/\s*$', f"{key} = {value}\n/", btxt, flags=re.MULTILINE)
        return text[:block.start()] + new_btxt + text[block.end():]

    try:
        # === Process lattice.nml ===
        with open(lattice_file, 'r') as f:
            content = f.read()
        
        # Extract lattice vectors (a(:,1), a(:,2), a(:,3))
        lattice_vectors = []
        for i in [1, 2, 3]:
            pattern = rf'a\s*\(\s*:\s*,\s*{i}\s*\)\s*=\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)'
            match = re.search(pattern, content)
            if match:
                vec = [float(match.group(1)), float(match.group(2)), float(match.group(3))]
                lattice_vectors.append(vec)
        
        if len(lattice_vectors) != 3:
            print(f"ERROR: Could not parse all 3 lattice vectors (found {len(lattice_vectors)})", file=sys.stderr)
            return False
        
        a_vec, b_vec, c_vec = np.array(lattice_vectors)
        
        # Extract atomic positions (Cartesian coordinates, normalized)
        positions = []
        crd_pattern = r'crd\s*\(\s*:\s*,\s*(\d+)\s*\)\s*=\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)'
        for match in re.finditer(crd_pattern, content):
            atom_idx = int(match.group(1))
            x, y, z = float(match.group(2)), float(match.group(3)), float(match.group(4))
            positions.append(np.array([x, y, z]))
        
        if not positions:
            print("ERROR: Could not parse atomic positions from lattice.nml", file=sys.stderr)
            return False
        
        n_atoms_orig = len(positions)
        print(f"  Original unit cell: {n_atoms_orig} atoms")
        
        # Create supercell positions (Cartesian)
        # For each repetition (ix, iy, iz), shift by ix*a + iy*b + iz*c
        supercell_positions = []
        for ix in range(nx):
            for iy in range(ny):
                for iz in range(nz):
                    for pos in positions:
                        new_pos = pos + ix * a_vec + iy * b_vec + iz * c_vec
                        supercell_positions.append(new_pos)
        
        n_atoms_super = len(supercell_positions)
        print(f"  Supercell: {n_atoms_super} atoms ({nx}×{ny}×{nz} = {nx*ny*nz} unit cells)")
        
        # Update nbas and related counts
        content = re.sub(r'(nbulk_bulk\s*=\s*)\d+', f'nbulk_bulk = {n_atoms_super}', content, flags=re.IGNORECASE)
        content = re.sub(r'(ntot\s*=\s*)\d+', f'ntot = {n_atoms_super}', content, flags=re.IGNORECASE)
        content = re.sub(r'(nbas\s*=\s*)\d+', f'nbas = {n_atoms_super}', content, flags=re.IGNORECASE)
        content = re.sub(r'(nrec\s*=\s*)\d+', f'nrec = {n_atoms_super}', content, flags=re.IGNORECASE)
        
        # Scale lattice vectors
        content = re.sub(
            r'(a\s*\(\s*:\s*,\s*1\s*\)\s*=\s*)([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)',
            lambda m: f"{m.group(1)}{float(m.group(2))*nx:.10f}, {float(m.group(3))*nx:.10f}, {float(m.group(4))*nx:.10f}",
            content,
            flags=re.IGNORECASE
        )
        
        content = re.sub(
            r'(a\s*\(\s*:\s*,\s*2\s*\)\s*=\s*)([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)',
            lambda m: f"{m.group(1)}{float(m.group(2))*ny:.10f}, {float(m.group(3))*ny:.10f}, {float(m.group(4))*ny:.10f}",
            content,
            flags=re.IGNORECASE
        )
        
        content = re.sub(
            r'(a\s*\(\s*:\s*,\s*3\s*\)\s*=\s*)([-\d.eE+]+)\s*,\s*([-\d.eE+]+)\s*,\s*([-\d.eE+]+)',
            lambda m: f"{m.group(1)}{float(m.group(2))*nz:.10f}, {float(m.group(3))*nz:.10f}, {float(m.group(4))*nz:.10f}",
            content,
            flags=re.IGNORECASE
        )
        
        # Replace atomic positions
        crd_start = re.search(r'crd\s*\(\s*:\s*,\s*1\s*\)', content)
        if not crd_start:
            print("ERROR: Could not find coordinate section", file=sys.stderr)
            return False
        
        # Find end of crd section
        crd_section_start = crd_start.start()
        lines = content[crd_section_start:].split('\n')
        crd_lines_count = sum(1 for line in lines if 'crd(' in line)
        
        temp_pos = crd_section_start
        for i in range(crd_lines_count):
            temp_pos = content.find('\n', temp_pos) + 1
        crd_section_end = temp_pos
        
        # Build new coordinate section
        new_crd_section = ""
        for i, pos in enumerate(supercell_positions, start=1):
            new_crd_section += f"crd(:, {i}) = {pos[0]:.10f}, {pos[1]:.10f}, {pos[2]:.10f}\n"
        
        new_content = content[:crd_section_start] + new_crd_section + content[crd_section_end:]
        
        # Update arrays that depend on atom count (broken symmetry: 1..N)
        for array_name in ['izp', 'no', 'iu', 'ib', 'irec']:
            array_start = re.search(rf'{array_name}\s*\(\s*1\s*\)', new_content)
            if array_start:
                array_section_start = array_start.start()
                lines = new_content[array_section_start:].split('\n')
                array_lines = sum(1 for line in lines if f'{array_name}(' in line)
                
                temp_pos = array_section_start
                for i in range(array_lines):
                    temp_pos = new_content.find('\n', temp_pos) + 1
                array_section_end = temp_pos
                
                new_array_section = ""
                for i in range(1, n_atoms_super + 1):
                    new_array_section += f"{array_name}({i}) = {i}\n"
                
                new_content = new_content[:array_section_start] + new_array_section + new_content[array_section_end:]
        
        output_lattice_file = Path(output_lattice_path)
        if in_place:
            backup_file = Path('lattice_original.nml.bak')
            shutil.copy2(lattice_file, backup_file)
            print(f"  ✓ Backup lattice file: {backup_file}")

        with open(output_lattice_file, 'w') as f:
            f.write(new_content)

        if in_place:
            print(f"  ✓ Updated {output_lattice_file} with supercell")
        else:
            print(f"  ✓ Wrote staged supercell lattice to {output_lattice_file}")
        
        # === Update input.nml to replicate labels ===
        input_file = Path(input_path)
        if input_file.exists():
            with open(input_file, 'r') as f:
                input_content = f.read()
            
            # Extract labels
            label_pattern = r"label\s*\(\s*(\d+)\s*\)\s*=\s*['\"]([^'\"]+)['\"]"
            orig_labels = {}
            for match in re.finditer(label_pattern, input_content):
                idx = int(match.group(1))
                label = match.group(2)
                if idx <= n_atoms_orig:
                    orig_labels[idx] = label
            
            # Extract ct values (match original label ordering)
            ct_pattern = r'ct\s*\(\s*(\d+)\s*\)\s*=\s*([\-\d.eE+]+)'
            orig_ct = {}
            for match in re.finditer(ct_pattern, input_content):
                idx = int(match.group(1))
                val = match.group(2)
                orig_ct[idx] = val
            
            if orig_labels:
                # Replicate labels for supercell (unique labels, broken symmetry)
                orig_label_keys = sorted(orig_labels.keys())
                label_meta = []
                for key in orig_label_keys:
                    label = orig_labels[key]
                    match = re.match(r'^(.*?)(\d+)$', label)
                    if match:
                        base = match.group(1)
                        start_num = int(match.group(2))
                    else:
                        base = label
                        start_num = 0
                    label_meta.append((base, start_num, label))
                
                orig_ct_values = []
                if orig_ct:
                    for key in orig_label_keys:
                        if key in orig_ct:
                            orig_ct_values.append(orig_ct[key])
                
                label_counts = {}
                super_labels = []
                super_ct = []
                source_labels = []

                if sqs_spec:
                    sqs_species, sqs_conc = parse_sqs_spec(sqs_spec)
                    assign, counts, sqs_obj = build_sqs_assignment(
                        positions=np.array(supercell_positions, dtype=float),
                        species=sqs_species,
                        concentrations=sqs_conc,
                        n_shells=sqs_shells,
                        n_steps=sqs_steps,
                        seed=sqs_seed,
                    )
                    print(f"  SQS enabled: {sqs_spec}")
                    print(f"  SQS shells={sqs_shells}, steps={sqs_steps}, seed={sqs_seed}")
                    print(f"  SQS objective={sqs_obj:.6e}")

                    for isite, ispec in enumerate(assign):
                        base = sqs_species[int(ispec)]
                        if base not in label_counts:
                            label_counts[base] = 0
                        label_counts[base] += 1
                        super_labels.append(f"{base}{label_counts[base]}")
                        source_labels.append(base)
                        if orig_ct_values:
                            super_ct.append(orig_ct_values[0])
                else:
                    for _ in range(nx * ny * nz):
                        for idx, key in enumerate(orig_label_keys):
                            base, start_num, src_label = label_meta[idx]
                            if base not in label_counts:
                                label_counts[base] = start_num - 1 if start_num > 0 else 0
                            label_counts[base] += 1
                            super_labels.append(f"{base}{label_counts[base]}")
                            source_labels.append(src_label)
                            if orig_ct_values:
                                super_ct.append(orig_ct_values[idx])
                new_ntype = len(super_labels)
                
                # Find label section and replace
                label_start = re.search(r"label\s*\(\s*1\s*\)", input_content)
                if label_start:
                    # Find end of label section
                    label_section_start = label_start.start()
                    lines = input_content[label_section_start:].split('\n')
                    label_lines = sum(1 for line in lines if 'label(' in line)
                    
                    temp_pos = label_section_start
                    for i in range(label_lines):
                        temp_pos = input_content.find('\n', temp_pos) + 1
                    label_section_end = temp_pos
                    
                    # Build new label section
                    new_label_section = ""
                    for i, label in enumerate(super_labels, start=1):
                        new_label_section += f"label({i}) = '{label}'\n"
                    
                    input_content = input_content[:label_section_start] + new_label_section + input_content[label_section_end:]
                    
                    # Ensure ntype in &lattice matches expanded labels
                    input_content = set_or_insert_lattice_scalar(input_content, "ntype", str(new_ntype))
                    
                    # Expand ct definitions to match ntype.
                    # Supports both ct(:)=... and ct(i)=... input styles.
                    if super_ct:
                        ct_start = re.search(r'ct\s*\(\s*(:|\d+)\s*\)', input_content, flags=re.IGNORECASE)
                        if ct_start:
                            ct_section_start = ct_start.start()
                            lines = input_content[ct_section_start:].split('\n')
                            ct_lines = sum(1 for line in lines if re.search(r'\bct\s*\(', line, flags=re.IGNORECASE))
                            
                            temp_pos = ct_section_start
                            for i in range(ct_lines):
                                temp_pos = input_content.find('\n', temp_pos) + 1
                            ct_section_end = temp_pos
                            
                            new_ct_section = ""
                            for i, val in enumerate(super_ct, start=1):
                                new_ct_section += f"ct({i}) = {val}\n"
                            
                            input_content = input_content[:ct_section_start] + new_ct_section + input_content[ct_section_end:]
                        else:
                            # No ct definition existed; insert per-type ct lines in &lattice
                            insert_ct = "".join([f"ct({i}) = {val}\n" for i, val in enumerate(super_ct, start=1)])
                            block = re.search(r'&lattice\b(.*?)/', input_content, flags=re.IGNORECASE | re.DOTALL)
                            if block:
                                btxt = block.group(0)
                                new_btxt = re.sub(r'/\s*$', insert_ct + "/", btxt, flags=re.MULTILINE)
                                input_content = input_content[:block.start()] + new_btxt + input_content[block.end():]
                    
                    output_input_file = Path(output_input_path)
                    if in_place:
                        input_backup = Path('input_original.nml.bak')
                        shutil.copy2(input_file, input_backup)
                        print(f"  ✓ Backup input file: {input_backup}")

                    with open(output_input_file, 'w') as f:
                        f.write(input_content)

                    if in_place:
                        print(f"  ✓ Updated {output_input_file} with replicated labels")
                    else:
                        print(f"  ✓ Wrote staged supercell input to {output_input_file}")
                    
                    # Create per-species .nml files for unique labels only for in-place mode
                    if in_place:
                        for new_label, src_label in zip(super_labels, source_labels):
                            src_file = Path(f"{src_label}.nml")
                            dest_file = Path(f"{new_label}.nml")
                            if src_file.exists() and not dest_file.exists():
                                shutil.copy2(src_file, dest_file)
        
        print(f"  ✓ Supercell creation complete")
        
        return True
        
    except Exception as e:
        print(f"ERROR creating supercell: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        return False


def print_summary_diff():
    """Print a summary of changes between old and new files."""
    print("\nSummary of Changes:")
    print("=" * 70)

    old_lattice = Path('lattice.nml')
    new_lattice = Path('lattice_new.nml')
    if old_lattice.exists() and new_lattice.exists():
        print(f"\nlattice.nml:")
        print(f"  Old size: {old_lattice.stat().st_size} bytes")
        print(f"  New size: {new_lattice.stat().st_size} bytes")
        print(f"  Change:   {new_lattice.stat().st_size - old_lattice.stat().st_size:+d} bytes")
    old_input = Path('input.nml')
    new_input = Path('input_new.nml')
    if old_input.exists() and new_input.exists():
        print(f"\ninput.nml:")
        print(f"  Old size: {old_input.stat().st_size} bytes")
        print(f"  New size: {new_input.stat().st_size} bytes")
        print(f"  Change:   {new_input.stat().st_size - old_input.stat().st_size:+d} bytes")
    print("=" * 70)


def _convert_cif_into_cwd(args):
    """``setup bulk --cif``: write lattice.nml/input.nml before the normal setup.

    The CIF is converted as a single unit cell; ``--supercell`` is applied by
    the setup itself, so it is not applied twice.
    """
    from .cif import CifConversionError, convert_cif

    try:
        files, conversion = convert_cif(
            args.cif,
            Path.cwd(),
            ct=args.ct,
            ct_neighbors=args.ct_neighbors,
            alat=args.alat,
            cell=args.cell,
            r2=args.r2,
            rc=args.rc,
            wav=args.wav,
            template=args.template,
            overwrite=args.overwrite_source,
        )
    except FileExistsError as exc:
        raise ValueError(f"{exc}; use --overwrite-source to replace them") from exc
    except CifConversionError:
        raise
    except OSError as exc:
        raise ValueError(f"CIF conversion failed: {exc}") from exc
    structure = conversion.structure
    print(f"\nConverted {args.cif}: {len(structure.sites)} atoms, "
          f"space group {structure.metadata.get('spacegroup', 'unknown')}, alat {conversion.alat:.6f} Å")
    print(_describe_ct(files))
    for message in conversion.warnings:
        print(f"  WARNING: {message}", file=sys.stderr)
    print("  Wrote lattice.nml and input.nml; review ct, r2 and the non-structural groups.")


def _run_setup_cli(args):
    """Translate legacy ``-S`` arguments, present results, and call the service."""
    print("=" * 70)
    print("RS-utils Lattice Setup")
    print("=" * 70)
    rec_steps = args.rec_steps
    if rec_steps is None:
        rec_steps = 200 if args.rec_method == "chebyshev" else 21
    try:
        spec = SetupSpec(
            cluster_type=args.cluster,
            empty_spheres=args.empty_spheres,
            min_empty_radius=args.min_empty_radius,
            max_empty_radius=args.max_empty_radius,
            lmx=args.lmx,
            rec_method=args.rec_method,
            rec_steps=rec_steps,
            lattice_dist=args.lattice_dist,
            basis_dist=args.basis_dist,
            alat_scale=args.alat_scale,
            seed=args.seed,
            mode_2d=args.mode_2d,
            z_iso_factor=args.z_iso_factor,
            supercell=tuple(args.supercell or (1, 1, 1)),
            sqs=args.sqs,
            sqs_shells=args.sqs_shells,
            sqs_steps=args.sqs_steps,
            sqs_seed=args.sqs_seed,
            preset=args.preset,
        )
        service_validate_setup_parameters(spec)
        if getattr(args, "cif", None):
            _convert_cif_into_cwd(args)
        service_validate_setup_inputs(Path.cwd())
    except (FileNotFoundError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        if args.json_report:
            try:
                failed_result = SetupResult(
                    status=OperationStatus.FAILED,
                    diagnostics=(
                        Diagnostic(
                            DiagnosticSeverity.ERROR,
                            ErrorCode.MISSING_INPUT if isinstance(exc, FileNotFoundError) else ErrorCode.SETUP_SPEC_INVALID,
                            str(exc),
                        ),
                    ),
                )
                write_setup_report(failed_result, args.json_report)
            except OSError as report_exc:
                print(f"ERROR: could not write JSON setup report: {report_exc}", file=sys.stderr)
        return 1

    print("\nConfiguration:")
    print(f"  Cluster type:      {spec.cluster_type}")
    print(f"  Empty spheres:     {'enabled' if spec.empty_spheres else 'disabled'}")
    if spec.empty_spheres:
        print(f"  Min radius:        {spec.min_empty_radius}")
        print(f"  Max radius:        {spec.max_empty_radius}")
    print(f"  LMAX override:     {spec.lmx}")
    print(f"  Rec method:        {spec.rec_method}")
    print(f"  Rec steps:         {spec.rec_steps}")
    if spec.preset is not None:
        print(f"  Preset:            {spec.preset}")
    print(f"  Lattice dist:      {spec.lattice_dist} alat")
    print(f"  Basis dist:        {spec.basis_dist} alat")
    print(f"  Alat scale:        {spec.alat_scale}")
    print(f"  2D mode:           {'enabled' if spec.mode_2d else 'disabled'}")
    if spec.mode_2d:
        rule = "(zmax-zmin) + 1.0*alat" if spec.z_iso_factor is None else f"isotropic (factor={spec.z_iso_factor})"
        print(f"  2D z rule:         {rule}")
    if spec.seed is not None:
        print(f"  Seed:              {spec.seed}")
    if spec.sqs is not None:
        print(f"  SQS spec:          {spec.sqs}")
        print(f"  SQS shells:        {spec.sqs_shells}")
        print(f"  SQS steps:         {spec.sqs_steps}")
        if spec.sqs_seed is not None:
            print(f"  SQS seed:          {spec.sqs_seed}")
    if args.supercell:
        print(f"  Supercell:         {'×'.join(str(value) for value in spec.supercell)}")
    for label, enabled in (("Verbose mode", args.verbose), ("Validation", args.validate), ("Summary", args.summary), ("Backup", args.backup), ("In-place update", args.in_place)):
        if enabled:
            print(f"  {label}:           enabled")
    print()
    if args.backup or args.in_place:
        print("Creating backup files...\n")
    result = SetupService().run(
        Path.cwd(),
        Path.cwd(),
        spec,
        in_place=args.in_place,
        backup=args.backup or args.in_place,
        # Preserve the established interactive behavior for owned cwd output
        # names while the library API defaults to collision-safe ``error``.
        collision_policy="replace",
    )
    if args.json_report:
        try:
            write_setup_report(result, args.json_report)
        except OSError as exc:
            print(f"ERROR: could not write JSON setup report: {exc}", file=sys.stderr)
            return 1
    if not result.success:
        for diagnostic in result.diagnostics:
            returncode = diagnostic.details.get("returncode")
            suffix = f" (returncode={returncode})" if returncode is not None else ""
            print(
                f"{diagnostic.severity.value.upper()}: {diagnostic.message}{suffix}",
                file=sys.stderr,
            )
        if result.stdout:
            print("--- Fortran worker stdout ---", file=sys.stderr)
            print(result.stdout, file=sys.stderr, end="" if result.stdout.endswith("\n") else "\n")
        if result.stderr:
            print("--- Fortran worker stderr ---", file=sys.stderr)
            print(result.stderr, file=sys.stderr, end="" if result.stderr.endswith("\n") else "\n")
        for diagnostic in result.diagnostics:
            for detail_name, label in (
                ("spheres_log_tail", "spheres.log tail"),
                ("radii_out_tail", "radii.out tail"),
            ):
                tail = diagnostic.details.get(detail_name)
                if tail:
                    print(f"--- {label} ---", file=sys.stderr)
                    print(tail, file=sys.stderr, end="" if tail.endswith("\n") else "\n")
        return 1
    if result.stdout:
        print(result.stdout, end="" if result.stdout.endswith("\n") else "\n")
    if args.verbose:
        print("Starting lattice processing...")
        print("Lattice processing completed.")
    print("\n" + "=" * 70)
    print("SUCCESS: Lattice processing completed")
    print("=" * 70)
    print("\nGenerated files:")
    for filename in result.candidate_files:
        path = Path(filename)
        if path.is_file():
            print(f"  ✓ {filename} ({path.stat().st_size} bytes)")
    if args.validate:
        print_validation_report(validate_output_files())
    if args.summary:
        print_summary_diff()
    if args.in_place:
        print("\nApplying in-place updates...")
        print("\nUpdated 2 file(s) in place.")
        print("Original files backed up with .bak extension.")
    else:
        print("\nNext steps:")
        print("  1. Review the generated files")
        if not args.validate:
            print("     (run with --validate to check file integrity)")
        if not args.summary:
            print("     (run with --summary to see detailed changes)")
        print("  2. Rename them to replace original files:")
        print("     mv lattice_new.nml lattice.nml")
        print("     mv input_new.nml input.nml")
        print("     (or use --in-place flag to do this automatically)")
        print("  3. Continue with exchange calculations:")
        print("     rsutil --exchange --cutoff 2.5")
    return 0
    
def main():
    """
    Command-line interface for rsutil.

    This function sets up the command-line argument parser and handles the
    execution of different functionalities based on the provided arguments.

    Parameters
    ----------
    None

    Returns
    -------
    None
    """
    parser = argparse.ArgumentParser(
        description="RS Tools Command Line Interface",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Single-run setup subcommands
  rsutil setup bulk                         # Process bulk lattice inputs
  rsutil setup cif structure.cif -o run            # CIF -> lattice.nml/input.nml
  rsutil setup bulk --cif structure.cif            # CIF -> input files -> setup
  rsutil setup surface --bulk bulk --output surface
  rsutil setup impurity --host bulk --xyz impurity.xyz --output impurity

  # Existing functionality (flags)
  rsutil -S                                 # Legacy bulk setup shortcut
  rsutil --lattice --data examples/bccFe    # Visualize lattice
  rsutil --exchange --cutoff 1.5            # Create exchange maps
  rsutil --export --jij jijso.out           # Export to UppASD
  
  # Band structure & DOS (subcommands)
  rsutil bands --lattice lattice.nml --nk 200            # Band structure
  rsutil bands --projections --projection orbital        # Orbital projections
  rsutil dos --mesh 8 8 8 --electrons 8.0                # DOS with Fermi level
  rsutil dos --mesh 10 10 10 --electrons 8.0 --moments   # DOS moments analysis
  
  # Band-Related Properties (Phase 2 - flags on bands subcommand)
  rsutil bands --altermagnetic --nk 100 --plot-splitting --plot-bands
                                      # Detect altermagnetic materials
  rsutil bands --berry --nk 150 --ahc --orbital-mag --plot-chern
                                      # Topological properties analysis
  rsutil bands --berry --nk 150 --chern-bands 0 1 2 --plot-berry 0
                                      # Calculate specific Chern numbers
        """,
    )

    # Create subparsers for new band/DOS functionality
    subparsers = parser.add_subparsers(dest="subcommand", help="Available subcommands")

    # Add band/DOS subcommands
    create_bands_parser(subparsers)
    create_dos_parser(subparsers)
    create_exchange_parser(subparsers)
    create_campaign_parser(subparsers)
    create_setup_parser(subparsers)
    create_viz_parser(subparsers)

    # Existing flags for backward compatibility
    parser.add_argument(
        "--setup", "-S", action="store_true", default=False, help="Process lattice"
    )
    parser.add_argument(
        "--lattice",
        "-L",
        action="store_true",
        default=False,
        help="Run visualizer for lattice input",
    )
    parser.add_argument(
        "--clust",
        "-C",
        action="store_true",
        default=False,
        help="Run visualizer for clust file",
    )
    parser.add_argument(
        "--exchange",
        "-J",
        action="store_true",
        default=False,
        help="Create exchange input files",
    )
    parser.add_argument(
        "--data",
        type=str,
        default=".",
        help="Directory for data files to be visualized",
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default="1.0",
        help="Cutoff for exchange interactions, in lattice units",
    )
    parser.add_argument(
        "--unique",
        action="store_true",
        default=False,
        help="Find only unique neighbors per shell (one representative per unique species-vector combination)",
    )
    parser.add_argument(
        "--include-onsite",
        action="store_true",
        default=False,
        help="Include each recursion site's zero-displacement onsite pair in generated exchange jobs",
    )
    parser.add_argument(
        "--shell-width",
        type=float,
        default=0.1,
        help="Legacy shell metadata parameter; does not define equivalence (default: 0.1)",
    )
    parser.add_argument(
        "--soc",
        action="store_true",
        default=False,
        help="Request SOC; must agree with the reference input's control.nsp",
    )
    parser.add_argument(
        "--magnetic-reference",
        choices=[
            "unknown",
            "collinear_fm",
            "afm",
            "ferrimagnetic",
            "noncollinear",
            "magnetic_space_group",
        ],
        default=None,
        help="Magnetic reference for symmetry reduction (default: collinear_fm, unknown for noncollinear nsp)",
    )
    parser.add_argument(
        "--magnetic-axis",
        nargs=3,
        type=float,
        metavar=("X", "Y", "Z"),
        default=None,
        help="Global magnetization axis for collinear-FM SOC reduction (default: 0 0 1)",
    )
    parser.add_argument(
        "--full-pairs",
        action="store_true",
        default=False,
        help="Disable symmetry reduction and generate the complete pair set",
    )
    parser.add_argument(
        "--max-pairs-per-job",
        "--max-pairs",
        dest="max_pairs_per_job",
        type=_non_negative_int,
        default=0,
        metavar="N",
        help=(
            "Split the exchange pairs of each atom into jobs of at most N pairs "
            "(Atom_1a, Atom_1b, ...) to bound memory use; 0 keeps all pairs of an "
            "atom in one Atom_<n> job (default: 0)"
        ),
    )
    parser.add_argument(
        "--rij-out",
        type=str,
        default=None,
        help="Write the legacy R_ij neighbor mapping to this file",
    )
    parser.add_argument(
        "--rij-format",
        choices=["json", "txt"],
        default="json",
        help="Format for --rij-out (default: json)",
    )
    parser.add_argument(
        "--force-legacy-collision",
        action="store_true",
        default=False,
        help="Allow explicit replacement of an unmarked legacy Atom_* directory",
    )
    parser.add_argument(
        "--export",
        "-E",
        action="store_true",
        default=False,
        help="Export RS-LMTO inputs to UppASD format",
    )
    parser.add_argument(
        "--jij",
        type=str,
        default=None,
        help="Path to jijso.out file to include in export",
    )
    parser.add_argument(
        "--dmi",
        type=str,
        default=None,
        help="Path to dijso.out / dmi file to include in export (DM vectors)",
    )
    parser.add_argument(
        "--report",
        type=str,
        default=None,
        help="report.out providing atomic spin moments (muB) for the UppASD momfile "
        "(default: report.out in --data; moments fall back to 1.0 if it is missing)",
    )
    parser.add_argument(
        "--out",
        type=str,
        default="uppasd_out",
        help="Output directory for exported UppASD files (relative to --data)",
    )
    parser.add_argument(
        "--lmto47",
        action="store_true",
        default=False,
        help="Export RS-LMTO lattice/input to LMTO47 CTRL format",
    )
    parser.add_argument(
        "--nspin",
        type=int,
        default=2,
        help="NSPIN value for LMTO47 export (default: 2)",
    )
    parser.add_argument(
        "--lmx",
        type=int,
        default=2,
        help="Maximum L channel override (default: 2; spd)",
    )
    parser.add_argument(
        "--preset",
        type=str.upper,
        choices=["KS"],
        default=None,
        help="Apply a setup preset (KS enables use_kspace in &self)",
    )
    parser.add_argument(
        "--rec-method",
        type=str,
        choices=["block", "chebyshev", "lanczos"],
        default="block",
        help="Recursion method for &control recur in setup output (default: block)",
    )
    parser.add_argument(
        "--rec-steps",
        type=int,
        default=None,
        help="Recursion steps for &control lld in setup output (default: 21, or 200 for chebyshev)",
    )
    parser.add_argument(
        "--lattice-dist",
        type=float,
        default=0.0,
        help="Std.dev of Gaussian lattice-vector distortion in units of alat (default: 0.0)",
    )
    parser.add_argument(
        "--basis-dist",
        type=float,
        default=0.0,
        help="Std.dev of Gaussian basis-vector distortion in units of alat (default: 0.0)",
    )
    parser.add_argument(
        "--alat-scale",
        type=float,
        default=1.0,
        help="Scale factor applied to alat before setup/export transforms (default: 1.0)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Random seed for reproducible lattice/basis distortions (default: random)",
    )
    parser.add_argument(
        "--2d",
        dest="mode_2d",
        action="store_true",
        default=False,
        help="Enable 2D setup mode and derive z-axis length before WS/ASA processing",
    )
    parser.add_argument(
        "--z-iso-factor",
        type=float,
        default=None,
        help="Isotropic-density surface margin factor for 2D z-axis derivation (requires --2d)",
    )
    parser.add_argument(
        "--sqs",
        type=str,
        default=None,
        help='Enable SQS assignment on all sites, e.g. --sqs "Fe=0.5,Ni=0.5"',
    )
    parser.add_argument(
        "--sqs-shells",
        type=int,
        default=3,
        help="Number of pair distance shells in SQS objective (default: 3)",
    )
    parser.add_argument(
        "--sqs-steps",
        type=int,
        default=5000,
        help="Number of MC swap steps for SQS optimization (default: 5000)",
    )
    parser.add_argument(
        "--sqs-seed",
        type=int,
        default=None,
        help="Random seed for SQS optimizer (default: random)",
    )
    parser.add_argument(
        "--cluster",
        type=str,
        default="periodic",
        choices=["periodic", "free"],
        help="Cluster type: periodic (default) or free",
    )
    parser.add_argument(
        "--empty_spheres",
        action="store_true",
        default=False,
        help="Enable empty sphere calculations",
    )
    parser.add_argument(
        "--min_empty_radius",
        type=float,
        default=1.2,
        help="Minimum empty sphere radius (default: 1.2)",
    )
    parser.add_argument(
        "--max_empty_radius",
        type=float,
        default=2.5,
        help="Maximum empty sphere radius (default: 2.5)",
    )
    parser.add_argument(
        '--verbose', '-v', action='store_true', default=False,
        help='Show detailed progress during processing'
    )
    parser.add_argument(
        '--summary', action='store_true', default=False,
        help='Print summary of changes after processing'
    )
    parser.add_argument(
        '--validate', action='store_true', default=False,
        help='Validate output files after generation'
    )
    parser.add_argument(
        '--json-report', type=str, default=None, metavar='PATH',
        help='Write a versioned machine-readable setup report to PATH'
    )
    parser.add_argument(
        '--backup', action='store_true', default=False,
        help='Create backup files before any operations'
    )
    parser.add_argument(
        '--in-place', action='store_true', default=False,
        help='Update input files in place (creates .bak backups)'
    )
    parser.add_argument(
        '--supercell', nargs=3, type=int, metavar=('NX', 'NY', 'NZ'),
        help='Create supercell by repeating unit cell NX×NY×NZ times'
    )

    args = parser.parse_args()

    # Handle subcommands first (new band/DOS functionality)
    if args.subcommand:
        if hasattr(args, "func"):
            return args.func(args)
        else:
            parser.print_help()
            return

    # Handle existing flag-based functionality (backward compatibility)
    # Process lattice if --setup flag is provided
    if args.setup:
        return _run_setup_cli(args)
    # Run visualizer for lattice or clust file if --lattice or --clust flag is provided
    elif args.lattice or args.clust:
        try:
            from .viz.rs_visualizer import rs_visualizer
        except ImportError:
            print(
                "ERROR: visualization requires the optional dependency extra; "
                "install with `pip install 'rsutil[visualization]'`",
                file=sys.stderr,
            )
            return 1
        rs_visualizer(args.data, clust=args.clust)
    # Create exchange input files if --exchange flag is provided
    elif args.exchange:
        try:
            exchange_map(
                cutoff=args.cutoff,
                unique=args.unique,
                shell_width=args.shell_width,
                soc=True if args.soc else None,
                magnetic_reference=args.magnetic_reference,
                magnetic_axis=(
                    None if args.magnetic_axis is None else tuple(args.magnetic_axis)
                ),
                full_pairs=args.full_pairs,
                include_onsite=args.include_onsite,
                max_pairs_per_job=args.max_pairs_per_job,
                rij_out=args.rij_out,
                rij_fmt=args.rij_format,
                source_dir=args.data,
                collision_policy="replace_generated",
                force_legacy_collision=args.force_legacy_collision,
            )
        except Exception as exc:
            print(f"ERROR: Exchange generation failed: {exc}", file=sys.stderr)
            sys.exit(1)
    # Export to LMTO47 CTRL if requested
    elif args.lmto47:
        if args.lmx < 0 or args.lmx > 3:
            print(f"ERROR: --lmx must be in [0,3], got {args.lmx}", file=sys.stderr)
            sys.exit(1)
        if args.lattice_dist < 0 or args.basis_dist < 0:
            print("ERROR: --lattice-dist and --basis-dist must be >= 0", file=sys.stderr)
            sys.exit(1)
        if args.alat_scale <= 0:
            print(f"ERROR: --alat-scale must be > 0, got {args.alat_scale}", file=sys.stderr)
            sys.exit(1)
        if args.z_iso_factor is not None and args.z_iso_factor <= 0:
            print(f"ERROR: --z-iso-factor must be > 0, got {args.z_iso_factor}", file=sys.stderr)
            sys.exit(1)
        if args.z_iso_factor is not None and not args.mode_2d:
            print("ERROR: --z-iso-factor requires --2d", file=sys.stderr)
        if not validate_sqs_parameters(args.sqs, args.sqs_shells, args.sqs_steps):
            sys.exit(1)
        if args.sqs is not None and args.supercell is None:
            print("ERROR: --sqs currently requires --supercell", file=sys.stderr)
            sys.exit(1)
        lattice_path = os.path.join(args.data, "lattice.nml")
        input_path = os.path.join(args.data, "input.nml")
        out_dir = os.path.join(args.data, args.out) if args.data else args.out

        staged_supercell = False
        staged_lattice = os.path.join(args.data, ".rsutil_supercell_lattice.nml")
        staged_input = os.path.join(args.data, ".rsutil_supercell_input.nml")

        if args.supercell:
            nx, ny, nz = args.supercell
            if nx < 1 or ny < 1 or nz < 1:
                print("ERROR: Supercell dimensions must be positive integers", file=sys.stderr)
                sys.exit(1)

            if args.in_place:
                ok_sc = create_supercell(
                    nx, ny, nz,
                    lattice_path=lattice_path,
                    input_path=input_path,
                    output_lattice_path=lattice_path,
                    output_input_path=input_path,
                    in_place=True,
                    sqs_spec=args.sqs, sqs_shells=args.sqs_shells,
                    sqs_steps=args.sqs_steps, sqs_seed=args.sqs_seed,
                )
            else:
                ok_sc = create_supercell(
                    nx, ny, nz,
                    lattice_path=lattice_path,
                    input_path=input_path,
                    output_lattice_path=staged_lattice,
                    output_input_path=staged_input,
                    in_place=False,
                    sqs_spec=args.sqs, sqs_shells=args.sqs_shells,
                    sqs_steps=args.sqs_steps, sqs_seed=args.sqs_seed,
                )
                staged_supercell = ok_sc

            if not ok_sc:
                print("ERROR: Failed to create supercell for LMTO47 export", file=sys.stderr)
                sys.exit(1)

        export_lattice = staged_lattice if staged_supercell else lattice_path
        export_input = staged_input if staged_supercell else input_path
        try:
            ctrl_file = export_ctrl(
                source=("rs_lmto", export_lattice, export_input),
                out_dir=out_dir,
                header="RS-tools export",
                nspin=args.nspin,
                lmx=args.lmx,
                lattice_dist=args.lattice_dist,
                basis_dist=args.basis_dist,
                alat_scale=args.alat_scale,
                seed=args.seed,
                mode_2d=args.mode_2d,
                z_iso_factor=args.z_iso_factor,
            )
            print(f"LMTO47 CTRL written to: {ctrl_file}")
        finally:
            if staged_supercell:
                if Path(staged_lattice).exists():
                    Path(staged_lattice).unlink()
                if Path(staged_input).exists():
                    Path(staged_input).unlink()
    # Export to UppASD if requested
    elif args.export:
        # default lattice path in data dir
        lattice_path = os.path.join(args.data, "lattice.nml")
        out_dir = os.path.join(args.data, args.out) if args.data else args.out
        export_from_files(
            lattice_nml=lattice_path,
            input_nml=None,
            clust=None,
            out_dir=out_dir,
            jij_file=args.jij,
            dij_file=args.dmi,
            report_file=(
                args.report
                if args.report is not None
                else os.path.join(args.data, "report.out")
            ),
        )
    # Print help message if no valid flag is provided
    else:
        parser.print_help()


if __name__ == "__main__":
    raise SystemExit(main())
