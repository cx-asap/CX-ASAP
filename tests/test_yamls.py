#!/usr/bin/env python3

import unittest

# import sys
# sys.path.insert(0,'./cx_asap/')
from system_files.utils import Config, Generate
from cxasap import yaml_extraction, echo_config_descriptions
import io
import os
import re
from contextlib import redirect_stdout
from pathlib import Path
import yaml
import cxasap


class testConfigValidation(unittest.TestCase):
    def test_module_cif_analysis_accepts_optional_zero_placeholders(self):
        conf_path = Path(cxasap.__file__).resolve().parent / "conf.yaml"
        original = conf_path.read_text()

        try:
            conf_path.write_text(
                yaml.dump(
                    {
                        "folder_containing_cifs": "/tmp/cifs",
                        "varying_cif_parameter": "_diffrn_ambient_temperature",
                        "reference_unit_cell": 0,
                        "lst_file_location": 0,
                        "cif_parameters": ["_cell_length_a", "_cell_length_b"],
                        "structural_analysis_bonds": False,
                        "structural_analysis_angles": False,
                        "structural_analysis_torsions": False,
                        "structural_analysis_hbonds": False,
                        "ADP_analysis": False,
                        "atoms_for_analysis": ["Fe1"],
                        "point_geometry_distances": [
                            {
                                "label": "Fe-Fe",
                                "point_1_atoms": "Fe1",
                                "point_2_atoms": "Fe2",
                                "point_1_symmetry": 0,
                                "point_2_symmetry": 0,
                            }
                        ],
                        "point_geometry_angles": [],
                        "point_geometry_torsions": [],
                        "point_geometry_plane_distances": [],
                        "mercury_output": False,
                        "rotation_reference_plane": [0, 0, 0],
                        "rotation_plane_definitions": [],
                        "mean_plane_definitions": [],
                        "calculate_interplane_angle": False,
                    },
                    sort_keys=False,
                )
            )
            ok, _ = cxasap.configuration_check("module-cif-analysis")
            self.assertTrue(ok)
        finally:
            conf_path.write_text(original)

    def test_module_rotation_planes_accepts_zero_interplane_angle_flag(self):
        conf_path = Path(cxasap.__file__).resolve().parent / "conf.yaml"
        original = conf_path.read_text()

        try:
            conf_path.write_text(
                yaml.dump(
                    {
                        "lst_file_location": "/tmp/x.lst",
                        "reference_plane": [1, 0, 0],
                        "calculate_interplane_angle": 0,
                    },
                    sort_keys=False,
                )
            )
            ok, _ = cxasap.configuration_check("module-rotation-planes")
            self.assertTrue(ok)
        finally:
            conf_path.write_text(original)

    def test_pipeline_rotation_planes_accepts_zero_interplane_angle_flag(self):
        conf_path = Path(cxasap.__file__).resolve().parent / "conf.yaml"
        original = conf_path.read_text()

        try:
            conf_path.write_text(
                yaml.dump(
                    {
                        "experiment_location": "/tmp/exp",
                        "reference_plane": [1, 0, 0],
                        "calculate_interplane_angle": 0,
                    },
                    sort_keys=False,
                )
            )
            ok, _ = cxasap.configuration_check("pipeline-rotation-planes")
            self.assertTrue(ok)
        finally:
            conf_path.write_text(original)


class testGenerate(unittest.TestCase):
    def setUp(self):
        """setup to test test system_files.utils.Generate to confirm
        parameter.yaml required subset is read and stored in self.param."""
        self.required_top_level = {
            "module-platon-squeeze": ["file_name"],
            "pipeline-platon-squeeze": ["experiment_location"],
            "module-platon-twinrotmat": ["file_name"],
            "pipeline-platon-twinrotmat": ["experiment_location"],
            "pipeline-shelxt-auto": ["experiment_location"],
            "module-adp-analysis": ["csv_path", "cell_path"],
            "module-refinement": [
                "structure_location",
                "reference_path",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
            ],
            "pipeline-refinement": [
                "experiment_location",
                "reference_path",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
            ],
            "pipeline-variable-position": [
                "location_of_frames",
                "experiment_name",
                "reference_structure_location",
                "reference_XDS_INP_location",
                "reference_background_files_location",
                "instrument_parameters_path",
                "instrument_cif_path",
                "chemical_formula",
                "crystal_habit",
                "crystal_colour",
                "max_crystal_dimension",
                "middle_crystal_dimension",
                "min_crystal_dimension",
                "mapping_step_size",
                "space_group_number",
                "space_group",
                "maximum_processors",
                "neggia_library",
                "total_angle",
                "wedge_angles",
                "min_pixels",
                "spot_maximum_centroid",
                "signal_pixel",
                "sepmin",
                "minimum_fraction_of_indexed_spots",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "atoms_for_rotation_analysis",
                "reference_plane",
                "calculate_geometry_set_distance",
                "geometry_set_1_atoms",
                "geometry_set_2_atoms",
                "geometry_set_1_symmetry",
                "geometry_set_2_symmetry",
            ],
            "module-point-geometry": [
                "lst_file_location",
                "point_geometry_distances",
                "point_geometry_angles",
                "point_geometry_torsions",
                "point_geometry_plane_distances",
                "mercury_output",
            ],
            "pipeline-point-geometry": [
                "experiment_location",
                "point_geometry_distances",
                "point_geometry_angles",
                "point_geometry_torsions",
                "point_geometry_plane_distances",
                "mercury_output",
            ],
            "pipeline-position-analysis": [
                "experiment_location",
                "reference_unit_cell",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "wedge_angles",
                "min_pixels",
                "spot_maximum_centroid",
                "signal_pixel",
                "sepmin",
                "mapping_step_size",
                "atoms_for_plane",
                "reference_plane",
                "calculate_geometry_set_distance",
                "geometry_set_1_atoms",
                "geometry_set_2_atoms",
                "geometry_set_1_symmetry",
                "geometry_set_2_symmetry",
            ],
            "pipeline-general": [
                "experiment_location",
                "reference_cif_location",
                "varying_cif_parameter",
                "varying_parameter_values",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
            ],
            "pipeline-general-extra": [
                "experiment_location",
                "reference_location",
                "varying_cif_parameter",
                "varying_parameter_values",
                "_chemical_formula_moiety",
                "_chemical_absolute_configuration",
                "_exptl_absorpt_correction_T_max",
                "_exptl_absorpt_correction_T_min",
                "_exptl_absorpt_correction_type",
                "_exptl_crystal_colour",
                "_exptl_crystal_description",
                "_exptl_crystal_size_max",
                "_exptl_crystal_size_mid",
                "_exptl_crystal_size_min",
                "_diffrn_detector",
                "_diffrn_detector_area_resol_mean",
                "_diffrn_detector_type",
                "_diffrn_measurement_device",
                "_diffrn_measurement_device_type",
                "_diffrn_measurement_method",
                "_diffrn_radiation_monochromator",
                "_diffrn_radiation_probe",
                "_diffrn_radiation_type",
                "_diffrn_radiation_wavelength",
                "_diffrn_source",
                "_diffrn_source_type",
                "_computing_cell_refinement",
                "_computing_data_collection",
                "_computing_data_reduction",
                "_computing_molecular_graphics",
                "_computing_publication_material",
                "_computing_structure_refinement",
                "_computing_structure_solution",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
            ],
            "module-intensity-compare": [
                "xprep_file_name",
                "a_axis",
                "b_axis",
                "c_axis",
                "alpha",
                "beta",
                "gamma",
                "h_condition_1",
                "h_condition_2",
                "k_condition_1",
                "k_condition_2",
                "l_condition_1",
                "l_condition_2",
                "h+k_condition_1",
                "h+k_condition_2",
                "h+l_condition_1",
                "h+l_condition_2",
                "k+l_condition_1",
                "k+l_condition_2",
                "h+k+l_condition_1",
                "h+k+l_condition_2",
                "include_h_0_condition_1",
                "include_h_0_condition_2",
                "include_k_0_condition_1",
                "include_k_0_condition_2",
                "include_l_0_condition_1",
                "include_l_0_condition_2",
            ],
            "pipeline-intensity-compare": [
                "data_location",
                "a_axis",
                "b_axis",
                "c_axis",
                "alpha",
                "beta",
                "gamma",
                "h_condition_1",
                "h_condition_2",
                "k_condition_1",
                "k_condition_2",
                "l_condition_1",
                "l_condition_2",
                "h+k_condition_1",
                "h+k_condition_2",
                "h+l_condition_1",
                "h+l_condition_2",
                "k+l_condition_1",
                "k+l_condition_2",
                "h+k+l_condition_1",
                "h+k+l_condition_2",
                "include_h_0_condition_1",
                "include_h_0_condition_2",
                "include_k_0_condition_1",
                "include_k_0_condition_2",
                "include_l_0_condition_1",
                "include_l_0_condition_2",
            ],
            "module-cif-merge": ["instrument_cif", "new_cif"],
            "module-make-instrument-cif": ["reference_cif"],
            "pipeline-cif-combine": ["location_of_cifs"],
            "pipeline-cif": [
                "experiment_location",
                "chemical_formula",
                "crystal_habit",
                "crystal_colour",
                "max_crystal_dimension",
                "middle_crystal_dimension",
                "min_crystal_dimension",
                "instrument_ending",
                "instrument_file",
                "structure_solution",
            ],
            "pipeline-rigaku-vt": [
                "experiment_location",
                "reference_location",
                "chemical_formula",
                "crystal_habit",
                "crystal_colour",
                "max_crystal_dimension",
                "middle_crystal_dimension",
                "min_crystal_dimension",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
            ],
            "pipeline-aus-synch-vt": [
                "location_of_autoprocess_folders",
                "experiment_name",
                "reference_location",
                "transformation_matrix",
                "chemical_formula",
                "crystal_habit",
                "crystal_colour",
                "max_crystal_dimension",
                "middle_crystal_dimension",
                "min_crystal_dimension",
                "refinements_to_check",
                "tolerance",
                "maximum_cycles",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "atoms_for_rotation_analysis",
                "reference_plane",
            ],
            "module-xds-cell-transform": ["XDS_ASCII_File_1", "XDS_ASCII_File_2"],
            "module-xds-reprocess": [
                "experiment_location",
                "XDS_INP_path",
                "xds_template_name",
            ],
            "module-xprep": [
                "experiment_location",
                "xprep_file_name",
                "space_group",
                "chemical_formula",
                "transformation_matrix",
            ],
            "pipeline-xds-reprocess": ["XDS_INP_path", "experiment_location"],
            "pipeline-xprep": [
                "experiment_location",
                "xprep_file_name",
                "space_group",
                "chemical_formula",
                "transformation_matrix",
            ],
            "pipeline-xprep-transform": [
                "experiment_location",
                "data_type",
                "lattice_type",
                "space_group",
                "chemical_formula",
                "transformation_matrix",
                "output_name",
            ],
            "module-cell-analysis": [
                "csv_location",
                "reference_unit_cell",
                "x_axis_header",
            ],
            "module-cif-read": [
                "folder_containing_cifs",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
            ],
            "module-rotation-planes": [
                "lst_file_location",
                "reference_plane",
                "calculate_interplane_angle",
            ],
            "module-structural-analysis": [
                "bond_data",
                "angle_data",
                "torsion_data",
                "hbond_data",
                "atoms_for_analysis",
            ],
            "pipeline-rotation-planes": [
                "experiment_location",
                "reference_plane",
                "calculate_interplane_angle",
            ],
            "pipeline-variable-analysis": [
                "experiment_location",
                "reference_unit_cell",
                "varying_cif_parameter",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
            ],
            "pipeline-position-analysis": [
                "experiment_location",
                "reference_unit_cell",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
                "wedge_angles",
                "min_pixels",
                "spot_maximum_centroid",
                "signal_pixel",
                "sepmin",
                "mapping_step_size",
                "atoms_for_plane",
                "reference_plane",
                "calculate_geometry_set_distance",
                "geometry_set_1_atoms",
                "geometry_set_2_atoms",
                "geometry_set_1_symmetry",
                "geometry_set_2_symmetry",
            ],
            "pipeline-temperature-analysis": [
                "experiment_location",
                "reference_unit_cell",
                "cif_parameters",
                "structural_analysis_bonds",
                "structural_analysis_angles",
                "structural_analysis_torsions",
                "structural_analysis_hbonds",
                "ADP_analysis",
                "atoms_for_analysis",
            ],
            "pipeline-AS-Brute": ["experiment_location"],
            "pipeline-AS-Brute-individual": ["experiment_location", "chemical_formula"],
            "module-molecule-reconstruction": [
                "reference_path",
                "atom_list",
                "bond_list",
                "starting_atom",
                "starting_coordinates",
                "a_gradient",
                "b_gradient",
                "c_gradient",
                "alpha_gradient",
                "beta_gradient",
                "gamma_gradient",
                "max_position",
                "min_position",
                "position_step_size",
            ],
        }

        self.generator = Generate()
        self.parameters = self.generator.param
        self.required_second_level = [
            list(required_keys) for required_keys in self.required_top_level.values()
        ]

    def test_required_top_level_keys(self):
        """Tests that top-level keys in parameter.yaml are all present and not empty."""
        self.assertTrue(self.required_top_level)
        for heading, required_keys in self.required_top_level.items():
            self.assertIn(heading, self.generator.param)
            self.assertIsInstance(self.generator.param[heading], list)
            for key in required_keys:
                self.assertIn(key, self.generator.param[heading])

    def test_cli_config_order_matches_parameter_yaml(self):
        """Checks that every module/pipeline keeps the same input order for CLI config generation and the YAML schema."""
        for heading, values in self.generator.param.items():
            if not isinstance(values, list):
                continue
            expected_order = list(values)
            actual_order = list(yaml_extraction(heading).keys())
            self.assertEqual(
                actual_order,
                expected_order,
                f"{heading} ordering mismatch between parameter.yaml and CLI/config generation",
            )

    def test_rigaku_vt_descriptions_follow_conf_order(self):
        """Checks that the configure descriptions for Rigaku VT follow the same order as the generated conf.yaml."""
        fields = yaml_extraction("pipeline-rigaku-vt")
        descriptions = {
            "ADP_analysis": "desc",
            "atoms_for_analysis": "desc",
            "chemical_formula": "desc",
            "cif_parameters": "desc",
            "crystal_colour": "desc",
            "crystal_habit": "desc",
            "experiment_location": "desc",
            "maximum_cycles": "desc",
            "max_crystal_dimension": "desc",
            "middle_crystal_dimension": "desc",
            "min_crystal_dimension": "desc",
            "reference_location": "desc",
            "refinements_to_check": "desc",
            "structural_analysis_bonds": "desc",
            "structural_analysis_angles": "desc",
            "structural_analysis_torsions": "desc",
            "structural_analysis_hbonds": "desc",
            "tolerance": "desc",
        }
        buffer = io.StringIO()
        with redirect_stdout(buffer):
            echo_config_descriptions(fields, descriptions)

        lines = [line.strip() for line in buffer.getvalue().splitlines() if line.startswith(" - ")]
        expected = [f"- {key}: {descriptions[key]}" for key in fields if key in descriptions]
        self.assertEqual(lines, expected)

    def test_multiple_commands_use_ordered_description_helper(self):
        """Checks that the shared helper preserves schema order for more than one configure path."""
        for heading in ["module-cif-read", "pipeline-point-geometry", "pipeline-temperature-analysis"]:
            fields = yaml_extraction(heading)
            descriptions = {key: "desc" for key in fields}
            buffer = io.StringIO()
            with redirect_stdout(buffer):
                echo_config_descriptions(fields, descriptions)
            lines = [line.strip() for line in buffer.getvalue().splitlines() if line.startswith(" - ")]
            expected = [f"- {key}: desc" for key in fields]
            self.assertEqual(lines, expected, f"ordered descriptions drifted for {heading}")

    def test_top_level_required(self):
        """Prevent deletions/typos in top level required modules"""
        required = set(self.required_top_level)
        present = set(self.parameters).intersection(required)
        self.assertEqual(required, present)

    def test_top_level_keys(self):
        """Prevent deletions/typos in key list of top level required modules"""
        present = []
        for key in self.required_top_level:
            present.append(self.parameters[key])
        self.assertEqual(self.required_second_level, present)


class testConfig(unittest.TestCase):
    def setUp(self):
        """setup the class for running below tests"""
        self.test = Config(test_mode=True)

        self.correct_filled_params = {
            "module-refinement": {
                "structure_location": "test_data/data/200K/200.ins",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            "pipeline-refinement": {
                "experiment_location": "test_data/data",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            "module-cif-merge": {
                "instrument_cif": "test_data/ref/instrument.cif",
                "new_cif": "test_data/data/200K/200.cif",
            },
            "module-make-instrument-cif": {"reference_cif": "test_data/ref/ref.cif"},
            "module-cif-read": {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "folder_containing_cifs": "test_data/data",
                "ADP_analysis": True,
            },
            "pipeline-cif": {
                "experiment_location": "test_data/data",
                "instrument_ending": False,
                "instrument_file": "instrument.cif",
                "structure_solution": "shelxt",
                "chemical_formula": "Cu C10 H14 O4",
                "crystal_habit": "needle",
                "crystal_colour": "blue",
                "max_crystal_dimension": 0.2,
                "middle_crystal_dimension": 0.08,
                "min_crystal_dimension": 0.05,
            },
            "module-cell-analysis": {
                "csv_location": "test_data/data/CIF_Parameters.csv",
                "reference_unit_cell": "test_data/ref/ref.res",
                "x_axis_header": "_diffrn_ambient_temperature",
            },
            "module-structural-analysis": {
                "atoms_for_analysis": ["Cu1"],
                "bond_data": "test_data/data/Bond_Lengths.csv",
                "angle_data": "test_data/data/Bond_Angles.csv",
                "torsion_data": "test_data/data/Bond_Torsions.csv",
                "hbond_data": False,
            },
            "pipeline-variable-analysis": {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "atoms_for_analysis": ["Cu1"],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "experiment_location": "test_data/data",
                "reference_unit_cell": "test_data/ref/ref.res",
            },
            "pipeline-general": {
                "experiment_location": "test_data/data",
                "reference_cif_location": "test_data/ref/ref.cif",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_bonds": True,
                "structural_analysis_angles": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "atoms_for_analysis": ["Cu1"],
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "varying_parameter_values": [
                    "200(2)",
                    "210(2)",
                    "220(2)",
                    "230(2)",
                    "240(2)",
                ],
            },
            "hello there": "General Kenobi",
        }

        self.correct_all_params = {
            "module-refinement": {
                "structure_location": "test_data/data/200K/200.ins",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            "pipeline-refinement": {
                "experiment_location": "test_data/data",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            "module-cif-merge": {
                "instrument_cif": "test_data/ref/instrument.cif",
                "new_cif": "test_data/data/200K/200.cif",
            },
            "module-make-instrument-cif": {"reference_cif": "test_data/ref/ref.cif"},
            "module-cif-read": {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "folder_containing_cifs": "test_data/data",
                "ADP_analysis": True,
            },
            "pipeline-cif": {
                "experiment_location": "test_data/data",
                "instrument_ending": False,
                "instrument_file": "instrument.cif",
                "structure_solution": "shelxt",
                "chemical_formula": "Cu C10 H14 O4",
                "crystal_habit": "needle",
                "crystal_colour": "blue",
                "max_crystal_dimension": 0.2,
                "middle_crystal_dimension": 0.08,
                "min_crystal_dimension": 0.05,
            },
            "module-cell-analysis": {
                "csv_location": "test_data/data/CIF_Parameters.csv",
                "reference_unit_cell": "test_data/ref/ref.res",
                "x_axis_header": "_diffrn_ambient_temperature",
            },
            "module-structural-analysis": {
                "atoms_for_analysis": ["Cu1"],
                "bond_data": "test_data/data/Bond_Lengths.csv",
                "angle_data": "test_data/data/Bond_Angles.csv",
                "torsion_data": "test_data/data/Bond_Torsions.csv",
                "hbond_data": False,
            },
            "pipeline-variable-analysis": {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "atoms_for_analysis": ["Cu1"],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "experiment_location": "test_data/data",
                "reference_unit_cell": "test_data/ref/ref.res",
            },
            "pipeline-general": {
                "experiment_location": "test_data/data",
                "reference_cif_location": "test_data/ref/ref.cif",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_bonds": True,
                "structural_analysis_angles": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "atoms_for_analysis": ["Cu1"],
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "varying_parameter_values": [
                    "200(2)",
                    "210(2)",
                    "220(2)",
                    "230(2)",
                    "240(2)",
                ],
            },
            "home_path": None,
            "analysis_path": None,
            "ref_path": None,
            "results_path": None,
            "failed_path": None,
            "ref_path_organised": None,
            "current_results_path": None,
            "process_counter": None,
            "hello there": "General Kenobi",
            "Structures_in_each_CIF": [None],
            "Successful_Positions": [None],
            "ref_a": None,
            "ref_b": None,
            "ref_c": None,
            "ref_alpha": None,
            "ref_beta": None,
            "ref_gamma": None,
            "ref_volume": None,
            "space_group": None,
            "frames_path": None,
            "XDS_inp_organised": None,
            "start_angle": None,
            "total_angle": None,
            "total_frames": None,
        }

        self.correct_fields = [
            {
                "structure_location": "test_data/data/200K/200.ins",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            {
                "experiment_location": "test_data/data",
                "reference_path": "test_data/ref/ref.res",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
            },
            {
                "instrument_cif": "test_data/ref/instrument.cif",
                "new_cif": "test_data/data/200K/200.cif",
            },
            {"reference_cif": "test_data/ref/ref.cif"},
            {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "folder_containing_cifs": "test_data/data",
                "ADP_analysis": True,
            },
            {
                "experiment_location": "test_data/data",
                "instrument_ending": False,
                "instrument_file": "instrument.cif",
                "structure_solution": "shelxt",
                "chemical_formula": "Cu C10 H14 O4",
                "crystal_habit": "needle",
                "crystal_colour": "blue",
                "max_crystal_dimension": 0.2,
                "middle_crystal_dimension": 0.08,
                "min_crystal_dimension": 0.05,
            },
            {
                "csv_location": "test_data/data/CIF_Parameters.csv",
                "reference_unit_cell": "test_data/ref/ref.res",
                "x_axis_header": "_diffrn_ambient_temperature",
            },
            {
                "atoms_for_analysis": ["Cu1"],
                "bond_data": "test_data/data/Bond_Lengths.csv",
                "angle_data": "test_data/data/Bond_Angles.csv",
                "torsion_data": "test_data/data/Bond_Torsions.csv",
                "hbond_data": False,
            },
            {
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "atoms_for_analysis": ["Cu1"],
                "structural_analysis_angles": True,
                "structural_analysis_bonds": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "experiment_location": "test_data/data",
                "reference_unit_cell": "test_data/ref/ref.res",
            },
            {
                "experiment_location": "test_data/data",
                "reference_cif_location": "test_data/ref/ref.cif",
                "refinements_to_check": 4,
                "tolerance": 0.005,
                "maximum_cycles": 10,
                "cif_parameters": [
                    "_cell_length_a",
                    "_cell_length_b",
                    "_cell_length_c",
                    "_cell_angle_alpha",
                    "_cell_angle_beta",
                    "_cell_angle_gamma",
                    "_cell_volume",
                    "_diffrn_reflns_av_R_equivalents",
                    "_diffrn_measured_fraction_theta_full",
                    "_diffrn_ambient_temperature",
                    "_refine_ls_R_factor_gt",
                ],
                "structural_analysis_bonds": True,
                "structural_analysis_angles": True,
                "structural_analysis_torsions": True,
                "structural_analysis_hbonds": False,
                "ADP_analysis": True,
                "atoms_for_analysis": ["Cu1"],
                "varying_cif_parameter": "_diffrn_ambient_temperature",
                "varying_parameter_values": [
                    "200(2)",
                    "210(2)",
                    "220(2)",
                    "230(2)",
                    "240(2)",
                ],
            },
            "General Kenobi",
        ]

    def test_config_true(self):
        """test correct message for self.cfg is returned when test_mode=True"""
        correct = "no conf.yaml file loaded"
        self.assertEqual(self.test.cfg, correct)

    def test_sys_true(self):
        """test contents of self.sys"""

        # Test that all the pre-filled fields that don't change are the same

        # First the intersection is checked - but this only checks top level and won't see if any of the parameters within each section have been removed or deleted

        required = set(self.correct_filled_params)
        present = set(self.test.sys).intersection(required)
        self.maxDiff = None
        self.assertEqual(required, present)

        # Makes sure that all the fields are present - note that the path changes from installation to usage

        # Checks that the new paths are correct (but only checks the new part added outside of the cx-asap package because depending on how the tests are run some of the files may not exist

        # Then changes the fields in the test to the old paths to make sure that it passes (assuming the new path does exist!)

        present_values = []
        for key in self.correct_filled_params:
            present_values.append(self.test.sys[key])

        for dic in present_values:
            for key in dic:
                if type(dic) == dict:
                    try:
                        if "test_data" in dic[key]:
                            original_path = re.search("test_data", dic[key])
                            new_path = dic[key][: original_path.start()]
                            if os.path.exists(new_path) == True:
                                dic[key] = dic[key][original_path.start() :]
                    except TypeError:
                        pass

        self.assertEqual(present_values, self.correct_fields)

        # Test that the fields that change are still present (but don't care what the value is)

        # Only system file, so we don't care what order the parameters appear in

        # I think the dumper used in the code vs the configuration does a different order

        correct_keys = sorted(list(self.correct_all_params.keys()))
        actual_keys = sorted(list(self.test.sys.keys()))
        self.assertEqual(correct_keys, actual_keys)


if __name__ == "__main__":
    unittest.main()
