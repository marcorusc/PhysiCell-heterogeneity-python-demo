"""PhysiCell's heterogeneity sample: settings in Python, simulation in physicellpy.

Run one model per process: python demo.py --run-dir runs/python --minutes 4320
The short demonstration uses the first 3 days of the original 45-day model.
"""
import argparse
import math
import os
from pathlib import Path

from physicell_config import PhysiCellConfig
import physicellpy as pc


def make_config(minutes):
    """Construct the sample using PhysiCell Settings' public API."""
    config = PhysiCellConfig()
    config.domain.set_bounds(-1000, 1000, -1000, 1000, -10, 10)
    config.domain.set_mesh(20, 20, 20)
    config.domain.set_2D(True)
    config.options.set_max_time(minutes)
    config.options.set_time_steps(dt_diffusion=0.01, dt_mechanics=0.1, dt_phenotype=6)
    config.options.set_parallel_threads(1)  # Also one thread in the C++ reference.
    config.options.set_random_seed(0)
    config.save_options.set_output_folder("output")
    config.save_options.set_full_data_options(interval=60, enable=True)
    config.save_options.set_svg_options(interval=60, enable=True)

    config.substrates.add_substrate(
        "oxygen", diffusion_coefficient=100000, decay_rate=0.1,
        initial_condition=38, dirichlet_enabled=True, dirichlet_value=38)
    for boundary in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"):
        config.substrates.set_dirichlet_boundary(
            "oxygen", boundary, enabled=boundary[0] != "z", value=38)
    config.substrates.set_track_internalized_substrates(True)

    # Remaining volume, death and mechanics values use the library defaults.
    cells = config.cell_types
    cells.add_cell_type("cancer cell")
    cells.set_cycle_model("cancer cell", "live")
    cells.set_cycle_transition_rate("cancer cell", 0, 0, 0.00072, fixed_duration=False)
    cells.clear_custom_data("cancer cell")
    cells.set_custom_data("cancer cell", "oncoprotein", 1.0)
    cells.set_cell_adhesion_affinities("cancer cell", {"cancer cell": 1.0})
    cells.set_attack_parameters("cancer cell", damage_rate=1, duration=0.1)
    cells.add_secretion("cancer cell", "oxygen", secretion_rate=0, uptake_rate=10)
    config.set_number_of_cells(0)  # We place the tumor disk ourselves below.
    config.add_user_parameter("tumor_radius", 250, units="micron")
    for name, value in {"mean": 1, "sd": 0.25, "min": 0, "max": 2}.items():
        config.add_user_parameter("oncoprotein_" + name, value, units="")
    return config


def tumor_phenotype(cell, phenotype, dt):
    """The original oxygen response, with proliferation scaled by oncoprotein."""
    pc.update_cell_and_death_parameters_O2_based(cell, phenotype, dt)
    if pc.get_single_signal(cell, "dead") > 0.5:
        cell.clear_update_phenotype()
        return
    rate = pc.get_single_behavior(cell, "cycle entry")
    protein = pc.get_single_signal(cell, "custom:oncoprotein")
    pc.set_single_behavior(cell, "cycle entry", rate * protein)


def setup_tumor():
    """Use the original hexagonal placement order and native random draws."""
    definition = pc.find_cell_definition("cancer cell")
    definition.parameters.o2_proliferation_saturation = 38
    definition.parameters.o2_reference = 38
    definition.set_update_phenotype(tumor_phenotype)
    spacing = 0.95 * 2.0 * definition.phenotype.geometry.radius
    radius = pc.parameters.doubles("tumor_radius")
    mean, sd, low, high = [pc.parameters.doubles("oncoprotein_" + name)
                           for name in ("mean", "sd", "min", "max")]

    def place(x, y):
        cell = pc.create_cell(definition)
        cell.position = [x, y, 0.0]
        # normal_random is the small binding addition in normal-random.patch.
        protein = min(high, max(low, pc.normal_random(mean, sd)))
        pc.set_single_behavior(cell, "custom:oncoprotein", protein)

    y, row = 0.0, 0
    while y < radius:
        x = 0.5 * spacing if row % 2 else 0.0
        while x < math.sqrt(radius * radius - y * y):
            place(x, y)
            if abs(y) > 0.01:
                place(x, -y)
            if abs(x) > 0.01:
                place(-x, y)
                if abs(y) > 0.01:
                    place(-x, -y)
            x += spacing
        y += spacing * math.sqrt(3.0) / 2.0
        row += 1


def heterogeneity_colors(cell):
    """The sample's SVG coloring; the movie independently reads saved cell data."""
    if pc.get_single_signal(cell, "dead") < 0.5:
        protein = pc.get_single_signal(cell, "custom:oncoprotein")
        shade = math.floor(protein / 2.0 * 255 + 0.5)
        color = f"rgb({shade},{shade},{255 - shade})"
        # Match the original sample's constant nuclear color (ASCII arithmetic).
        return [color, color, "rgb(57,52,49)", "black"]
    if pc.get_single_signal(cell, "apoptotic") > 0.5:
        return ["rgb(255,0,0)", "black", "rgb(125,0,0)", "black"]
    if pc.get_single_signal(cell, "necrotic") > 0.5:
        return ["rgb(250,138,38)", "black", "rgb(139,69,19)", "black"]
    return ["black"] * 4


def run(run_dir, minutes):
    run_dir.mkdir(parents=True, exist_ok=False)
    os.chdir(run_dir)  # PhysiCell resolves configuration paths from this folder.
    Path("config").mkdir()
    Path("output").mkdir()
    config = make_config(minutes)
    errors = config.validate()
    if errors:
        raise ValueError(errors)
    config.save_xml("config/PhysiCell_settings.xml")
    pc.initialize("config/PhysiCell_settings.xml")
    setup_tumor()
    pc.save_multicellds("output/initial")
    pc.svg_options.length_bar = 200
    pc.set_svg_coloring_function(heterogeneity_colors)
    pc.save_svg("output/initial.svg", cell_coloring="custom")
    # The legend constructs a temporary cell, advancing the native cell ID.
    # Reproduce that call too, so subsequent daughter IDs match the C++ run.
    pc.save_svg_legend("output/legend.svg", cell_coloring="custom")

    # Match the native sample's save-before-step loop, including its final step.
    next_save, index, dt = 0.0, 0, pc.diffusion_dt()
    while pc.current_time() < pc.max_time() + 0.1 * dt:
        if pc.current_time() > next_save - 0.5 * dt:
            pc.save_multicellds(f"output/output{index:08d}")
            pc.save_svg(f"output/snapshot{index:08d}.svg", cell_coloring="custom")
            print(f"Saved {pc.current_time():.0f} min; {len(pc.all_cells())} cells", flush=True)
            index += 1
            next_save += 60
        pc.step()
    pc.save_multicellds("output/final")
    pc.save_svg("output/final.svg", cell_coloring="custom")
    print(f"Completed at {pc.current_time():.8f} min", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=Path("runs/python"))
    parser.add_argument("--minutes", type=float, default=4320)
    args = parser.parse_args()
    if not math.isfinite(args.minutes) or args.minutes <= 0:
        parser.error("--minutes must be finite and positive")
    run(args.run_dir.resolve(), args.minutes)
