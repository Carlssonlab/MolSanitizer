import math
import argparse
import contextlib
import io
import unittest
import tempfile
import time
import os
import shutil
import tarfile
import gzip
import lzma
import bz2
import subprocess

from pathlib import Path
import platform
from types import SimpleNamespace
from unittest.mock import patch


from pandas import DataFrame, Series, read_csv
from rdkit import Chem

from msani import cli
from msani.batchmode import (
    Split_Submit_jobs,
    cleanup_script,
    parse_flags_single_job,
    prepare_batch_input,
)
from msani.conformers import conformers, mol2writer, utils
from msani.conformers.conformers import CPP_AVAILABLE, ConformerGenerator
from msani.db2.db2writer import write_db2
from msani.filtering.filters import (
    Filters,
    _normalize_logp_condition,
)
from msani.io import parsers

OS = platform.system()
machine = platform.machine().lower()

try:  # OEB output is optional: commercial toolkits + a licence (OE_LICENSE)
    from openeye import oechem as _oechem
    OE_LICENSED = _oechem.OEChemIsLicensed()
except ImportError:
    OE_LICENSED = False


class Test_MolSanitizer(unittest.TestCase):
    def setUp(self):
        # Always restore a durable directory, including after assertions fail
        # and a TemporaryDirectory containing the current directory is removed.
        os.chdir(self.path)
        self.addCleanup(os.chdir, self.path)

    @classmethod
    def setUpClass(cls):
        """Set up class-level paths before running tests."""
        original_dir = Path.cwd()
        cls.addClassCleanup(os.chdir, original_dir)
        cls.path = Path(__file__).resolve().parent / "goldenData"
        try:
            os.chdir(cls.path)  # Ensure test runs in the correct directory
        except FileNotFoundError:
            print(f"Warning: Directory {cls.path} not found, using default")

    
    def test_single_input(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_data100.txt'],
                                                ['test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_single_input.txt')
    
    def test_multiple_inputs(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_data100.txt',
                                                 f'{self.path}/in_stereo.txt'],
                                                 ['test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_multiple_inputs.txt')
            
    @unittest.skipIf(OS == "Windows",
                     "Skipping Bash merge test on Windows.")
    def test_read_input_file_streams_compressed_inputs(self):
        contents = b'CC ethanol\nCCC propane\n'
        compressors = (
            (gzip.open, 'gzip'),
            (bz2.open, 'bz2'),
            (lzma.open, 'xz'),
        )

        with tempfile.TemporaryDirectory() as temp_dir:
            for index, (compressed_open, expected_compression) in enumerate(compressors):
                # Deliberately omit the usual extension: detection is based on
                # the file signature rather than its name.
                input_path = Path(temp_dir) / f'input-{index}.smi'
                with compressed_open(input_path, 'wb') as stream:
                    stream.write(contents)

                with self.subTest(compression=expected_compression):
                    self.assertEqual(
                        cli.detect_input_compression(input_path),
                        expected_compression,
                    )
                    with cli.read_input_file(
                        input_path,
                        is_extended=False,
                        is_synthon=False,
                    ) as chunks:
                        self.assertEqual(chunks.chunksize, cli.READ_CHUNK_SIZE)
                        frame = next(chunks)
                    self.assertEqual(frame.to_dict('records'), [
                        {'smiles': 'CC', 'ids': 'ethanol'},
                        {'smiles': 'CCC', 'ids': 'propane'},
                    ])
    @unittest.skipIf(OS == "Windows",
                     "Skipping Bash merge test on Windows.")
    def test_batch_streams_compressed_inputs_into_indexed_data(self):
        contents = b''.join(
            f'C molecule-{index}\n'.encode('utf-8') for index in range(5)
        )
        compressors = (
            (gzip.open, 'gzip'),
            (bz2.open, 'bz2'),
            (lzma.open, 'xz'),
        )

        with tempfile.TemporaryDirectory() as temp_dir:
            for index, (compressed_open, compression) in enumerate(compressors):
                input_path = Path(temp_dir) / f'batch-input-{index}.smi'
                output_dir = Path(temp_dir) / f'indexed-{index}'
                with compressed_open(input_path, 'wb') as stream:
                    stream.write(contents)

                with self.subTest(compression=compression):
                    n_jobs = prepare_batch_input(input_path, output_dir, 2)
                    data_path = output_dir / 'input.data'
                    offsets = [
                        int(value)
                        for value in (
                            output_dir / 'input.offsets'
                        ).read_text().splitlines()
                    ]

                    self.assertEqual(n_jobs, 3)
                    self.assertFalse(data_path.is_symlink())
                    self.assertEqual(data_path.read_bytes(), contents)
                    self.assertEqual(len(offsets), n_jobs + 1)
                    self.assertEqual([
                        data_path.read_bytes()[start:end].count(b'\n')
                        for start, end in zip(offsets, offsets[1:])
                    ], [2, 2, 1])
    @unittest.skipIf(OS == "Windows",
                     "Skipping Bash merge test on Windows.")
    def test_batch_indexes_plain_input_without_copying_it(self):
        contents = b'C first\nCC second\nCCC third'
        with tempfile.TemporaryDirectory() as temp_dir:
            input_path = Path(temp_dir) / 'input.smi'
            output_dir = Path(temp_dir) / 'indexed'
            input_path.write_bytes(contents)

            n_jobs = prepare_batch_input(input_path, output_dir, 2)

            self.assertEqual(n_jobs, 2)
            self.assertTrue((output_dir / 'input.data').is_symlink())
            self.assertEqual((output_dir / 'input.data').read_bytes(), contents)
            offsets = [
                int(value)
                for value in (
                    output_dir / 'input.offsets'
                ).read_text().splitlines()
            ]
            self.assertEqual(offsets, [0, len(b'C first\nCC second\n'), len(contents)])

    @unittest.skipIf(OS == "Windows",
                     "Skipping Bash merge test on Windows.")
    def test_batch_merge_orders_shards_numerically(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            processed_dir = Path(temp_dir) / 'in' / 'processed'
            processed_dir.mkdir(parents=True)
            for name, contents in (
                ('in10_clean.smi', 'ten\n'),
                ('in2_clean.smi', 'two\n'),
                ('in1_clean.smi', 'one\n'),
            ):
                (processed_dir / name).write_text(contents)

            definition_start = cleanup_script.index('    merge_shards() {')
            definition_end = cleanup_script.index(
                '    if ! merge_shards',
                definition_start,
            )
            merge_definition = cleanup_script[
                definition_start:definition_end
            ]
            merge_command = (
                merge_definition
                + "\nmerge_shards in/processed 'in*_clean*' "
                + 'in/processed/processed.smi\n'
            )
            subprocess.run(
                ['bash', '-c', merge_command],
                cwd=temp_dir,
                check=True,
            )

            self.assertEqual(
                (processed_dir / 'processed.smi').read_text(),
                'one\ntwo\nten\n',
            )
            self.assertEqual(
                list(processed_dir.glob('in*_clean*')),
                [],
            )

    @unittest.skipIf(OS == "Windows",
                     "Skipping native split test on Windows.")
    def test_batch_submission_uses_indexing_as_the_counting_pass(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            first_input = temp_path / 'first.smi'
            second_input = temp_path / 'second.smi'
            first_input.write_text('C first\n' * 5)
            second_input.write_text('C second\n' * 3)

            args, parser = parsers.parseArguments([], batch_mode=True)
            args.input_files = [first_input, second_input]
            args.proj_name = 'test-project'
            args.partition = None
            args.mem = None
            args.lines = 2
            args.timelimit = 1
            args.max_jobs = 10
            args.whole_node = False
            args.whole_node_cores = 1
            args.test = False

            real_subprocess_run = subprocess.run
            submissions = []

            def run_command(command, *command_args, **command_kwargs):
                if isinstance(command, list) and command[0] == 'squeue':
                    return SimpleNamespace(stdout='', returncode=0)
                if isinstance(command, list) and command[0] == 'sbatch':
                    submissions.append(command)
                    return SimpleNamespace(returncode=0)
                return real_subprocess_run(
                    command,
                    *command_args,
                    **command_kwargs,
                )

            previous_dir = Path.cwd()
            try:
                os.chdir(temp_path)
                with (
                    patch(
                        'msani.batchmode.count_input_lines',
                        side_effect=AssertionError(
                            'batch submission must not make a counting pass'
                        ),
                    ),
                    patch('msani.batchmode.time.sleep'),
                    patch('msani.batchmode.write_single_job_script'),
                    patch('msani.batchmode.subprocess.run', side_effect=run_command),
                    patch('msani.config.load_defaults', return_value=({'MAX_ARRAY_SIZE': 2, 'MAX_LIMIT_PROJECT': 5000}, {})),
                    patch('msani.batchmode.default_job_memory_mb', return_value=1000) as default_memory,
                    contextlib.redirect_stdout(io.StringIO()) as output,
                ):
                    Split_Submit_jobs(args, parser)
            finally:
                os.chdir(previous_dir)

            default_memory.assert_called_once_with(None)
            self.assertIn('only 1000 MB of memory by default', output.getvalue())

            # The oversized first input is skipped without preventing the
            # independently valid second input from being submitted.
            self.assertFalse((temp_path / 'first').exists())
            second_dir = temp_path / 'second'
            self.assertTrue((second_dir / 'input.data').is_symlink())
            self.assertEqual(
                (second_dir / 'input.offsets').read_text().splitlines(),
                ['0', '18', '27'],
            )
            self.assertEqual(len(list(second_dir.glob('in*.smi'))), 0)
            self.assertEqual(len(list(second_dir.glob('in*.lock'))), 2)
            self.assertEqual(submissions, [
                ['sbatch', '--array=0-1%10', 'submit_msani.sh'],
            ])
    
    def test_removesalts(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_salt.txt'],
                                                ['removesalts', 'test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_salt_clean.txt')

    def test_removesalts_custom_salt_library(self):
        """--saltlib replaces the default salt list: acetate is dropped from it,
        so sodium acetate keeps its acetic acid instead of being stripped away."""
        # Read from the installed package: CI runs this file from a copied test dir.
        import pkgutil
        lines = pkgutil.get_data('msani', 'Data/salt_stripping.txt').decode().splitlines()
        custom = [line for line in lines if not line.endswith(' acetate')]
        self.assertEqual(len(lines) - len(custom), 1)
        with tempfile.TemporaryDirectory() as temp_dir:
            salt_file = Path(temp_dir) / 'custom_salts.txt'
            salt_file.write_text('\n'.join(custom) + '\n')
            args = self.generate_mock_arguments([f'{self.path}/in_salt.txt'],
                                                ['removesalts', 'test'], temp_dir)
            args.saltlib = salt_file
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_salt_custom.txt')

    def test_tautomers(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_tautomers.txt'],
                                                ['tautomers', 'test'], temp_dir)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_tautomers.txt')

    def test_fragment_preservation(self):
        for stage, modes in (
            ('tautomerizer', ['tautomers']),
            ('ionizer', ['protonation']),
            ('combined', ['tautomers', 'protonation']),
            ('removesalts_combined', ['removesalts', 'tautomers', 'protonation']),
        ):
            with self.subTest(stage=stage), tempfile.TemporaryDirectory() as temp_dir:
                args = self.generate_mock_arguments(
                    [f'{self.path}/in_fragments.txt'],
                    ['neutralize', 'test', *modes], temp_dir)
                cli.clean_data(args)
                self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_fragments_{stage}.txt')

    def test_neutralizer_fragment_preservation(self):
        # Boronate and fake-sulfonium rules run as reactions; untouched
        # fragments such as ethanol must survive them.
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments(
                [f'{self.path}/in_fragments_neutralizer.txt'],
                ['neutralize', 'test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_fragments_neutralizer.txt')

    def test_ionization_fragment_states_share_ph(self):
        # A pH range must keep the fragments at the same pH in each product.
        for pH_range in (0, 4):
            with self.subTest(pH_range=pH_range), tempfile.TemporaryDirectory() as temp_dir:
                args = self.generate_mock_arguments(
                    [f'{self.path}/in_fragments_ph_range.txt'],
                    ['protonation', 'neutralize', 'test'], temp_dir)
                args.protlib = f'{self.path}/fragment_protonation_rules.txt'
                args.pH = 7
                args.pH_range = pH_range
                cli.clean_data(args)
                self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_fragments_ph_range{pH_range}.txt')

    def test_ionizer_cached_rules_match_full_scan(self):
        # Skipping rules the match cache rules out must not change the output.
        from msani.moltransform.ionizer import Ionizer
        from msani.moltransform.neutralizer import Neutralizer

        ionizer = Ionizer(pH=7, pH_range=2)
        with open(f'{self.path}/in_protonation.txt') as handle:
            smiles_list = [line.split()[0] for line in handle if line.strip()]

        for smiles in smiles_list:
            with self.subTest(smiles=smiles):
                mol = Neutralizer.neutralize_mol(Chem.MolFromSmiles(smiles))
                expected = {}
                seen_combinations = set()
                for pH in ionizer.pH_values:
                    # Reference: uncached matching and a scan of every rule.
                    combination = ionizer.check_duplicated_rule_combs(mol, pH)
                    if combination in seen_combinations:
                        continue
                    seen_combinations.add(combination)
                    expected.update(ionizer.apply_reactions_mols(
                        mol, ionizer.rules_across_pH[pH]))
                self.assertEqual(ionizer.ionize(smiles=smiles), list(expected))

    def test_ionizer_rejects_unparsable_smiles(self):
        from msani.moltransform.ionizer import Ionizer

        with self.assertRaises(ValueError):
            Ionizer().ionize(smiles='not_a_smiles')

    def test_tautomer_fragment_limit(self):
        # Twenty repeated fragments have 21 possible combinations; the CLI
        # must retain 20 complete molecules under the default enumeration cap.
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments(
                [f'{self.path}/in_fragments_tautomer_limit.txt'],
                ['tautomers', 'no-taurdkit', 'no-neutralize', 'test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_fragments_tautomer_limit.txt')

    def test_tautomers_extended(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_extended_tautomers.txt'],
                                                ['tautomers','extended-tautomers', 'test'], temp_dir)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_extended_tautomers.txt')

    def test_tautomers_pseudo_chiralities(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_pseudochiral.txt'],
                                                ['tautomers', 'test'], temp_dir)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_pseudochiral.txt')

    def test_tautomers_pseudo_chiral_no_duplicates(self):
        """The enumeration seed from TautomerEnumerator must get a canonical key,
        otherwise cis/trans ring stereo lets the same tautomer be collected twice."""
        from msani.moltransform.tautomerizer import Tautomerizer
        tautomers = Tautomerizer().tautomerize(
            smiles='Cc1nc(O)nc(C(NC[C@H]2C[C@H](C2)C(NCC3CCCC3)=O)=O)c1')
        self.assertEqual(len(tautomers), 2)
        self.assertEqual(tautomers, [Chem.CanonSmiles(smiles) for smiles in tautomers])

    def test_painsfilter(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_pains.txt'],
                                                ['pains', 'test'], temp_dir)
            cli.clean_data(args)
            self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                              f'{self.path}/out_pains.txt')

    def test_unwanted(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_unwanted.txt'],
                                                ['test'], temp_dir)
            # Test all filters work together
            args.unwanted = ['Regular','Special','Optional']
            cli.clean_data(args)
            with self.subTest(msg="Checking unwanted all:"):
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_unwanted_all_rejected.txt')
         
            args.unwanted = ['Regular','Optional']
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking unwanted Regular and Optional:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_unwanted_regular_optional_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_unwanted_regular_optional_rejected.txt')

            # Test if filters works together
            args.unwanted = ['Regular']
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking unwanted Regular:"):
                self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_unwanted_regular_clean.txt')
                self.compareFiles(f'{temp_dir}/dummy_output_rejected.txt',
                                  f'{self.path}/out_unwanted_regular_rejected.txt')

            args.unwanted = ['Special']
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking unwanted Special:"):
                self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_unwanted_special_clean.txt')
                self.compareFiles(f'{temp_dir}/dummy_output_rejected.txt',
                                  f'{self.path}/out_unwanted_special_rejected.txt')

            args.unwanted = ['Optional']
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking unwanted Optional:"):
                self.compareFiles(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_unwanted_optional_clean.txt')
                self.compareFiles(f'{temp_dir}/dummy_output_rejected.txt',
                                  f'{self.path}/out_unwanted_optional_rejected.txt')

    def test_descriptor_filter(self):
        os.chdir(self.path)
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_data100.txt'],
                                                ['test'], temp_dir)
            # Test all filters work together
            args.ha = '17-25'
            cli.clean_data(args)
            with self.subTest(msg="Checking HA 17-25:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_ha1725_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_ha1725_rejected.txt')
            
            args.ha = '>24'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking HA >24:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_ha_over24_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_ha_over24_rejected.txt')

            args.ha = None
            self.remove_temp_text_files(temp_dir)
            args.logp = '100-200'
            cli.clean_data(args)
            with self.subTest(msg="Checking logP 100-200:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_logp_100200_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_logp_100200_rejected.txt')

            args.logp = '<=350'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking logP <=350:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_logp_350_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_logp_350_rejected.txt')

            with self.subTest(msg="Checking logP condition normalization:"):
                expected_conditions = {
                    '3.5': '350',
                    '350': '350',
                    ' <= 3.50 ': '<=350',
                    '.5': '50',
                    '1.0-3.5': '100-350',
                    '-2.5--1.0': '-250--100',
                }
                for condition, expected in expected_conditions.items():
                    self.assertEqual(
                        _normalize_logp_condition(condition), expected
                    )
                with self.assertRaises(ValueError):
                    _normalize_logp_condition('1-2-3')
                signed_range_mask = Filters.filter_mask(
                    Series([-300, -150, -50]),
                    _normalize_logp_condition('-2.5--1.0'),
                    'logp',
                )
                self.assertEqual(signed_range_mask.tolist(), [False, True, False])

            args.logp = '<=3.50'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking native-scale logP <=3.50:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_logp_350_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_logp_350_rejected.txt')
            
            args.logp = None
            args.mw = '>=300'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking MW >=300:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_mw_300_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_mw_300_rejected.txt')

            args.mw = None
            args.hba = '<=4'
            args.hbd = '<=2'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking HBA <=4 HBD <=2:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_hba4_hbd2_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_hba4_hbd2_rejected.txt')

            args.hba = None
            args.hbd = None
            args.fsp3 = '0.2-0.7'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking FSP3 0.2-0.7:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_fsp3_0.2-0.7_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_fsp3_0.2-0.7_rejected.txt')

            args.fsp3 = None
            args.tpsa = '50-100'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking TPSA 50-100:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_tpsa50-100_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_tpsa50-100_rejected.txt')

            args = self.generate_mock_arguments([f'{self.path}/in_chiral.txt'], ['test'], temp_dir)
            args.hba = None
            args.hbd = None
            args.chiral = '<=2'
            self.remove_temp_text_files(temp_dir)
            cli.clean_data(args)
            with self.subTest(msg="Checking chiral <=2:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_chiral_clean.txt')
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_chiral_rejected.txt')

    def test_create_customfiles(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_unwanted.txt'], 
                                                ['test'], temp_dir)
            
            with self.subTest(msg="Checking creation of customized filter file:"):
                cli.generateCustomTemplate(args, 'filter_out.txt')
                self.assertTrue(Path(f"{args.prefix}.txt").exists(),
                                "Custom unwanted filter file was not created.")
                
            with self.subTest(msg="Checking if customized filter file is applied:"):
                args.custom = f"{args.prefix}.txt"
                cli.clean_data(args)
                self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                      f'{self.path}/out_unwanted_all_rejected.txt')
                os.remove(f"{args.prefix}.txt")

            with self.subTest(msg="Checking if customized protonation file is generated:"):
                args.custom = None
                cli.generateCustomTemplate(args, 'ionizations_v3.txt')
                self.assertTrue(Path(f"{args.prefix}.txt").exists(),
                                "Custom protonation file was not created.")
            
            with self.subTest(msg="Checking if customized protonation file is applied:"):
                args.protonation_library = f"{args.prefix}.txt"
                args.protonation = True
                args.pH = 7
                args.pH_range = 0
                args.input_files = [f'{self.path}/in_protonation.txt']
                cli.clean_data(args)
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/ph7_clean.txt')
                os.remove(f"{args.prefix}.txt")

            with self.subTest(msg="Checking if customized tautomer file is generated:"):
                args.protonation = False
                cli.generateCustomTemplate(args, 'tautomers_v3.txt')
                self.assertTrue(Path(f"{args.prefix}.txt").exists(),
                                "Custom tautomer file was not created.")
                
            with self.subTest(msg="Checking if customized tautomer file is applied:"):
                args.tautomer_library = f"{args.prefix}.txt"
                args.tautomers = True
                args.input_files = [f'{self.path}/in_tautomers.txt']
                cli.clean_data(args)
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/out_tautomers.txt')
                os.remove(f"{args.prefix}.txt")
            
    def test_stereoisomers(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_stereo.txt'],
                                                ['stereoisomers', 'test', ], temp_dir)
            args.max_isomers = 128
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_stereo.txt')
    
    def test_stereoisomers_complex(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_stereo_complex.txt'],
                                                ['stereoisomers', 'test'], temp_dir)
            # Force the timeout to expire before the first isomer: none is
            # produced and the input SMILES must be kept.  What a realistic
            # timeout returns is covered by
            # test_stereoisomers_timeout_returns_partial_set.
            args.stereo_timeout = 1e-6
            args.max_isomers = 128
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_stereo_complex.txt')

    def test_stereoisomers_ring_system_filter(self):
        """Bridgehead configurations that cannot exist in 3D are discarded
        from their parities alone, matching what embedding would reject."""
        import msani_stereoisomers as ms
        smiles = 'OC1CC2CCC1C2O'  # a norbornane diol
        options = {'randomSeed': 42, 'tryEmbedding': False}
        unfiltered = ms.enumerate_stereoisomers(
            smiles, {**options, 'useRingSystemFilter': False})
        filtered = ms.enumerate_stereoisomers(smiles, options)
        embedded = ms.enumerate_stereoisomers(
            smiles, {**options, 'tryEmbedding': True,
                     'useRingSystemFilter': False, 'embedMaxAttempts': 0})
        self.assertEqual(len(unfiltered), 16)
        self.assertEqual(len(filtered), 8)
        self.assertEqual(sorted(filtered), sorted(embedded))

    def test_stereoisomers_embedding_cap_keeps_valid_isomers(self):
        """Capping the embedding attempts must not cost valid isomers of a
        large flexible molecule."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': True}
        # Orlistat: plain distance geometry needs ~180 attempts per isomer,
        # far more than the default cap.
        orlistat = 'CCCCCCCCCCCC(CC1OC(=O)C1CCCCCC)OC(=O)C(CC(C)C)NC=O'
        self.assertEqual(len(ms.enumerate_stereoisomers(orlistat, options)), 16)

    def test_stereoisomers_timeout_returns_partial_set(self):
        """A timeout that expires part-way returns the isomers validated so
        far: a subset of the full set, never an isomer the full run rejects."""
        import msani_stereoisomers as ms
        with open(f'{self.path}/in_stereo_complex.txt') as handle:
            smiles = handle.read().split()[0]
        options = {'randomSeed': 42, 'tryEmbedding': True, 'maxIsomers': 128}
        full = ms.enumerate_stereoisomers(smiles, options)
        self.assertGreater(len(full), 1)
        start = time.perf_counter()
        # Short enough to expire part-way on most machines; the assertions
        # hold wherever it happens to cut.
        partial = ms.enumerate_stereoisomers(
            smiles, {**options, 'timeout': 0.05})
        elapsed = time.perf_counter() - start
        self.assertLessEqual(set(partial), set(full))
        # The embedding running at the deadline may overshoot it by up to
        # 1 s; allow some slack for a loaded machine.
        self.assertLess(elapsed, 5)

    def test_stereoisomers_ring_system_filter_keeps_possible_isomers(self):
        """Ring fusions that exist in both configurations, and spiro
        centres, must pass the filter untouched."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': False}
        must_keep = {
            'decalin': 'C1CCC2CCCCC2C1',
            'bicyclo[3.3.0]octane': 'C1CC2CCCC2C1',
            'hydrindane': 'C1CCC2CCCC2C1',
            'spiro[5.5]undecane': 'CC1CCCC2(C1)CCCC(C)C2',
        }
        for name, smiles in must_keep.items():
            with self.subTest(name):
                unfiltered = ms.enumerate_stereoisomers(
                    smiles, {**options, 'useRingSystemFilter': False})
                filtered = ms.enumerate_stereoisomers(smiles, options)
                self.assertGreater(len(unfiltered), 1)
                self.assertEqual(sorted(filtered), sorted(unfiltered))

    def test_stereoisomers_ring_system_filter_cage_systems(self):
        """On cage and bridged polycyclic systems the filter must fire, and
        must never discard an isomer that embedding accepts."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': False}
        cages = {
            'adamantane': 'CC12CC3CC(C1)CC(O)(C3)C2',
            'camphor': 'CC1(C)C2CCC1(C)C(=O)C2',
            'tropine': 'CN1C2CCC1CC(O)C2',
        }
        for name, smiles in cages.items():
            with self.subTest(name):
                unfiltered = ms.enumerate_stereoisomers(
                    smiles, {**options, 'useRingSystemFilter': False})
                filtered = ms.enumerate_stereoisomers(smiles, options)
                embedded = ms.enumerate_stereoisomers(
                    smiles, {**options, 'tryEmbedding': True,
                             'useRingSystemFilter': False,
                             'embedMaxAttempts': 0})
                self.assertLess(len(filtered), len(unfiltered))
                self.assertLessEqual(set(embedded), set(filtered))

    def test_stereoisomerizer_exposes_ring_system_filter(self):
        """The filter is on by default in Stereoisomerizer and can be
        switched off."""
        from msani.moltransform.stereoisomers import Stereoisomerizer
        smiles = 'OC1CC2CCC1C2O'  # a norbornane diol
        default = Stereoisomerizer(randomSeed=42).enumerate(smiles)
        unfiltered = Stereoisomerizer(
            randomSeed=42, useRingSystemFilter=False).enumerate(smiles)
        self.assertEqual(len(default), 8)
        self.assertEqual(len(unfiltered), 16)

    # A PITA compound with one stereocentre left open.  Both isomers embed
    # (ETKDGv3 and plain distance geometry, 20/20 seeds), but the capped
    # internal-coordinate embedding rejects them with seed 42.
    PITA_ONE_CENTRE_OPEN = (
        'C[S@@H+]([O-])C[C@@](C)(O)C1OC(=O)C=C2[C@@]3(C)C[C@@H]4O[C@H]4'
        '[C@@]4(C)C(=O)O[C@@H]([C@H]43)[C@@H]3O[C@@]213')

    def test_stereoisomers_embedding_fallback_keeps_valid_isomers(self):
        """An isomer the capped embedding rejects is retried with the
        uncapped ETKDGv3 embedding before it is declared non-physical."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': True, 'maxIsomers': 0}
        for attempts in (20, 0):
            with self.subTest(embedMaxAttempts=attempts):
                isomers = ms.enumerate_stereoisomers(
                    self.PITA_ONE_CENTRE_OPEN,
                    {**options, 'embedMaxAttempts': attempts})
                self.assertEqual(len(isomers), 2)

    def test_stereoisomers_embedding_fallback_keeps_strained_trans_fusion(self):
        """trans-Bicyclo[4.1.0]heptane exists (ETKDGv3 embeds it for every
        seed), but the capped embedding never embeds it.  The fallback must
        keep both trans enantiomers next to the cis (meso) isomer."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': True, 'maxIsomers': 0}
        isomers = ms.enumerate_stereoisomers('C1CCC2CC2C1', options)
        self.assertEqual({Chem.CanonSmiles(smi) for smi in isomers},
                         {Chem.CanonSmiles(smi) for smi in (
                             'C1CC[C@H]2C[C@H]2C1',     # cis
                             'C1CC[C@@H]2C[C@H]2C1',    # trans
                             'C1CC[C@H]2C[C@@H]2C1')})  # trans

    def test_stereoisomers_embed_attempts_zero_skips_capped_embedding(self):
        """embedMaxAttempts=0 uses only the plain uncapped embedding, as before
        the capped embedding was introduced."""
        import msani_stereoisomers as ms
        options = {'randomSeed': 42, 'tryEmbedding': True, 'maxIsomers': 0,
                   'embedMaxAttempts': 0}
        self.assertEqual(len(ms.enumerate_stereoisomers(
            self.PITA_ONE_CENTRE_OPEN, options)), 2)
        # The ring-system filter alone decides the norbornane diol.
        self.assertEqual(len(ms.enumerate_stereoisomers(
            'OC1CC2CCC1C2O', options)), 8)

    def test_msani_passes_stereo_embedding_options(self):
        """Msani and the msani CLI pass the ring-system filter switch and
        the embedding attempts on to Stereoisomerizer."""
        from msani.api import Msani
        default = Msani(stereoisomers=True)
        default._prepare_transformers()
        options = default._transformers['stereo'].options
        self.assertTrue(options['useRingSystemFilter'])
        self.assertEqual(options['embedMaxAttempts'], 20)

        custom = Msani(stereoisomers=True, stereo_ring_filter=False,
                       stereo_embed_attempts=0)
        custom._prepare_transformers()
        options = custom._transformers['stereo'].options
        self.assertFalse(options['useRingSystemFilter'])
        self.assertEqual(options['embedMaxAttempts'], 0)
        with self.assertRaises(ValueError):
            Msani(stereoisomers=True, stereo_embed_attempts=-1)

        args = parsers.parseArguments([])
        self.assertTrue(args.stereo_ring_filter)
        self.assertEqual(args.stereo_embed_attempts, 20)
        args, parser = parsers.parseArguments(
            ['--no-stereo_ring_filter', '--stereo_embed_attempts', '0'],
            batch_mode=True)
        self.assertFalse(args.stereo_ring_filter)
        self.assertEqual(args.stereo_embed_attempts, 0)
        flags = parse_flags_single_job(args, parser)
        self.assertIn('--no-stereo_ring_filter', flags)
        self.assertIn("--stereo_embed_attempts '0'", flags)
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            parsers.parseArguments(['--stereo_embed_attempts', '-1'])

        created = []
        with tempfile.TemporaryDirectory() as temp_dir, \
                patch.object(cli, 'Msani', side_effect=lambda **kw: created.append(kw) or Msani(**kw)):
            args = self.generate_mock_arguments(
                [f'{self.path}/in_stereo.txt'], ['stereoisomers', 'test'], temp_dir)
            args.stereo_ring_filter = False
            args.stereo_embed_attempts = 5
            cli.clean_data(args)
        self.assertFalse(created[0]['stereo_ring_filter'])
        self.assertEqual(created[0]['stereo_embed_attempts'], 5)

    def test_neutralize(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_neutralize.txt'],
                                                ['neutralize', 'test', ], temp_dir)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_neutralize.txt')

    def test_protonation(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_protonation.txt'],
                                                ['protonation', 'test'], temp_dir)
            # These reference files cover the previous single-pH range.
            # Keep checking that -r 0 reproduces that behavior after 0.8.0.
            args.pH_range = 0
            args.pH = 7
            cli.clean_data(args)
            with self.subTest(msg="Checking pH 7:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/ph7_clean.txt')

            self.remove_temp_text_files(temp_dir)
            
            args.pH = 5
            cli.clean_data(args)
            with self.subTest(msg="Checking pH 5:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/ph5_clean.txt')
            self.remove_temp_text_files(temp_dir)

            args.pH = 9
            cli.clean_data(args)
            with self.subTest(msg="Checking pH 9:"):
                self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                      f'{self.path}/ph9_clean.txt')
            self.remove_temp_text_files(temp_dir)

    def test_standardization(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args = self.generate_mock_arguments([f'{self.path}/in_standardize.txt'],
                                                ['standardize', 'test'], temp_dir)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_standardize.txt')

    def test_integrity(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            from msani.io import parsers
            args = self.generate_mock_arguments([f'{self.path}/in_enamine.txt'],
                                                ['extended','lazy', 'test'], temp_dir)
            args.pH_range = 0  # Existing reference output uses the pre-0.8.0 range.
            args = parsers.Sanitycheck(args)
            cli.clean_data(args)
            self.compare_relative(f'{temp_dir}/dummy_output_clean.txt',
                                  f'{self.path}/out_enamine_clean.txt')
            self.compare_relative(f'{temp_dir}/dummy_output_rejected.txt',
                                  f'{self.path}/out_enamine_rejected.txt')
        os.chdir(self.path)

    def test_sdf_generation(self):
        tmp_obj = tempfile.TemporaryDirectory()
        temp_dir = tmp_obj.name
        with self.subTest(msg="Generating SDF file with 1 ring conformation:"):
            args = self.generate_mock_arguments([f'{self.path}/in_confgen.smi'],
                                                ['gen3d', 'test'], temp_dir)
            args.prefix = Path(temp_dir)
            args.format = ['sdf']
            cli.clean_data(args)
            self.assertTrue(Path(f"{temp_dir}/sdf/3,4-diclorophenol.sdf").exists(),
                        "SDF file was not created.")
            # If produce 2 conformers
            with open(f"{temp_dir}/sdf/3,4-diclorophenol.sdf") as sdf_file:
                conf = 0
                for line in sdf_file:
                    if line.strip().endswith('M  END'):
                        conf += 1
                del sdf_file
            self.assertEqual(conf, 2, "SDF file was not created correctly.")

        with self.subTest(msg="Generating SDF file with 2 ring conformations (sulfonamide/cyclohexane):"):
            args = self.generate_mock_arguments([f'{self.path}/in_sulfonamide.smi'],
                                                ['gen3d', 'test'], temp_dir)
            args.prefix = Path(temp_dir)
            args.format = ['sdf']
            cli.clean_data(args)
            self.assertTrue(Path(f"{temp_dir}/sdf/N-Methylbenzenesulfonamide.nr0.sdf").exists(),
                        "SDF file was not created.")
            self.assertTrue(Path(f"{temp_dir}/sdf/N-Methylbenzenesulfonamide.nr1.sdf").exists(),
                        "SDF file was not created.")
            # If sdf file can be read back
            with open(f"{temp_dir}/sdf/N-Methylbenzenesulfonamide.nr0.sdf") as sdf_file:
                lines = ''
                for line in sdf_file: 
                    if line.strip().startswith('M  END'):
                        lines += line
                        break
                    else: lines += line
                mol = Chem.MolFromMolBlock(lines)
                del sdf_file
                if mol is None:
                    raise ValueError("The molecule was not written correctly")
                
            with open(f"{temp_dir}/sdf/N-Methylbenzenesulfonamide.nr1.sdf") as sdf_file:
                lines = ''
                for line in sdf_file: 
                    if line.strip().endswith('M  END'):
                        lines += line
                        break
                    else: lines += line
                mol = Chem.MolFromMolBlock(lines)
                del sdf_file
                if mol is None:
                    raise ValueError("The molecule was not written correctly")
        os.chdir(self.path)

    @unittest.skipUnless(OE_LICENSED, "OpenEye toolkits not installed or not licensed")
    def test_oeb_generation(self):
        """OEB output: one record per molecule, carrying every conformer the SDF output carries."""
        from openeye import oechem

        def read_oeb(path):
            ifs = oechem.oemolistream()
            self.assertTrue(ifs.open(str(path)), "OEB file could not be read back.")
            # the iterator reuses one molecule object, so copy each one out
            mols = [oechem.OEMol(mol) for mol in ifs.GetOEMols()]
            ifs.close()
            return mols

        def sdf_conformers(temp_dir, name):
            total = 0
            for part in sorted(Path(f"{temp_dir}/sdf").glob(f"{name}*.sdf")):
                with open(part) as sdf_file:
                    total += sum(1 for line in sdf_file if line.strip().endswith('M  END'))
            return total

        cases = ((f'{self.path}/in_confgen.smi', '3,4-diclorophenol'),
                 (f'{self.path}/in_sulfonamide.smi', 'N-Methylbenzenesulfonamide'))  # 2 ring conformations

        for smi, name in cases:
            with self.subTest(msg=f"One OEB file per molecule: {name}"):
                tmp_obj = tempfile.TemporaryDirectory()
                temp_dir = tmp_obj.name
                args = self.generate_mock_arguments([smi], ['gen3d', 'test'], temp_dir)
                args.prefix = Path(temp_dir)
                args.format = ['oeb', 'sdf']
                cli.clean_data(args)

                oeb = Path(f"{temp_dir}/oeb/{name}.oeb.gz")
                self.assertTrue(oeb.exists(), "OEB file was not created.")
                mols = read_oeb(oeb)
                self.assertEqual(len(mols), 1,
                                 "Ring-conformer groups must be merged into one molecule.")
                self.assertEqual(mols[0].GetTitle(), name, "Title was not preserved.")
                self.assertEqual(mols[0].NumConfs(), sdf_conformers(temp_dir, name),
                                 "OEB and SDF conformer counts differ.")
                os.chdir(self.path)

        with self.subTest(msg="One OEB library per input file:"):
            tmp_obj = tempfile.TemporaryDirectory()
            temp_dir = tmp_obj.name
            smi, name = cases[1]
            args = self.generate_mock_arguments([smi], ['gen3d', 'test'], temp_dir)
            args.prefix = Path(temp_dir)
            args.format = ['oeb.lib', 'sdf']
            cli.clean_data(args)

            libraries = list(Path(f"{temp_dir}/oeb").glob("*.oeb.gz"))
            self.assertEqual(len(libraries), 1, "Exactly one OEB library expected.")
            mols = read_oeb(libraries[0])
            self.assertEqual([mol.GetTitle() for mol in mols], [name],
                             "The library must hold one record per molecule.")
            self.assertEqual(mols[0].NumConfs(), sdf_conformers(temp_dir, name),
                             "OEB library and SDF conformer counts differ.")

            # A second pass over the same input (the next chunk of a large file, or a
            # resumed run) must extend the library, not truncate it or duplicate records.
            os.chdir(self.path)
            cli.clean_data(args)
            mols = read_oeb(libraries[0])
            self.assertEqual([mol.GetTitle() for mol in mols], [name],
                             "Re-running must neither drop nor duplicate molecules.")
            self.assertFalse(list(Path(f"{temp_dir}/oeb").glob("restart_*")),
                             "The restart copy of the library was not cleaned up.")
        os.chdir(self.path)
        shutil.rmtree(f"{temp_dir}")
        tmp_obj.cleanup()

    def test_mol2_sulfur_types_match_corina(self):
        def atom_types(block):
            section = block.split('@<TRIPOS>ATOM\n', 1)[1]
            section = section.split('@<TRIPOS>', 1)[0]
            return [line.split()[5] for line in section.splitlines()
                    if line.strip()]

        reference = {}
        for block in (self.path / 'S-aro.mol2').read_text().split('@<TRIPOS>MOLECULE\n')[1:]:
            reference[block.splitlines()[0]] = atom_types(block)

        with tempfile.TemporaryDirectory() as temp_dir:
            for line in (self.path / 'S-aro.smi').read_text().splitlines():
                smiles, name = line.split()
                for explicit_hs in (False, True):
                    with self.subTest(molecule=name, explicit_hs=explicit_hs):
                        mol = Chem.MolFromSmiles(smiles)
                        self.assertIsNotNone(mol)
                        if explicit_hs:
                            mol = Chem.AddHs(mol)
                        # Coordinates do not affect typing; avoid stochastic embedding.
                        mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()))
                        output = Path(temp_dir) / f'{name}.mol2'
                        mol2writer.Mol2Writer(mol).write_mol2(output)
                        generated = atom_types(output.read_text())
                        self.assertEqual(
                            [t for t in generated if t.startswith('S.')],
                            [t for t in reference[name] if t.startswith('S.')])
                        self.assertNotIn('S.ar', generated)
                        self.assertEqual([t for t in generated if t != 'H'],
                                         [t for t in reference[name] if t != 'H'])
                        if name == 'aro-S4':
                            bonds = output.read_text().split('@<TRIPOS>BOND\n')[1]
                            ring_bonds = [row.split()[3] for row in bonds.splitlines()
                                          if all(int(i) <= 6 for i in row.split()[1:3])]
                            self.assertEqual(ring_bonds, ['ar'] * 6)

    def test_mol2_sulfur_functional_groups(self):
        for smiles, expected in [('CSC', 'S.3'), ('C=S', 'S.2'),
                                 ('CS(=O)C', 'S.o'), ('CS(=O)(=O)C', 'S.o2')]:
            with self.subTest(smiles=smiles):
                mol = Chem.MolFromSmiles(smiles)
                mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()))
                writer = mol2writer.Mol2Writer(mol)
                self.assertEqual([writer.atom_types[a.GetIdx()] for a in mol.GetAtoms()
                                  if a.GetSymbol() == 'S'], [expected])

    def test_mol2_generation(self):
        tmp_obj = tempfile.TemporaryDirectory()
        temp_dir = tmp_obj.name
        with self.subTest(msg="Generating mol2 file with 1 ring conformation:"):
            args = self.generate_mock_arguments([f'{self.path}/in_confgen.smi'],
                                                ['gen3d', 'test'], temp_dir)
            args.prefix = Path(temp_dir)
            args.format = ['mol2']
            cli.clean_data(args)
            self.assertTrue(Path(f"{temp_dir}/mol2/3,4-diclorophenol.mol2").exists(),
                        "mol2 file was not created.")
            # If the mol2 file can be read
            with open(f"{temp_dir}/mol2/3,4-diclorophenol.mol2") as mol2_file:
                lines = ''
                for line in mol2_file: 
                    if line.strip().startswith('@<TRIPOS>MOLECULE'):
                        if lines == '': lines += line
                        else: break
                    else: lines += line
                mol = Chem.MolFromMol2Block(lines)
                del mol2_file
                if mol is None:
                    raise ValueError("The molecule was not written correctly")
            

        with self.subTest(msg="Generating mol2 file with 2 ring conformations (sulfonamide/cyclohexane):"):
            args = self.generate_mock_arguments([f'{self.path}/in_sulfonamide.smi'],
                                                ['gen3d', 'test'], temp_dir)
            args.prefix = Path(temp_dir)
            args.format = ['mol2']
            cli.clean_data(args)
            self.assertTrue(Path(f"{temp_dir}/mol2/N-Methylbenzenesulfonamide.nr0.mol2").exists(),
                        "mol2 file was not created.")
            self.assertTrue(Path(f"{temp_dir}/mol2/N-Methylbenzenesulfonamide.nr1.mol2").exists(),
                        "mol2 file was not created.")
            # If the mol2 file can be read
            with open(f"{temp_dir}/mol2/N-Methylbenzenesulfonamide.nr0.mol2") as mol2_file:
                lines = ''
                for line in mol2_file: 
                    if line.strip().startswith('@<TRIPOS>MOLECULE'):
                        if lines == '': lines += line
                        else: break
                    else: lines += line
                mol = Chem.MolFromMol2Block(lines)
                if mol is None:
                    raise ValueError("The molecule was not written correctly")
                del mol2_file
                
            with open(f"{temp_dir}/mol2/N-Methylbenzenesulfonamide.nr1.mol2") as mol2_file:
                lines = ''
                for line in mol2_file: 
                    if line.strip().startswith('@<TRIPOS>MOLECULE'):
                        if lines == '': lines += line
                        else: break
                    else: lines += line
                mol = Chem.MolFromMol2Block(lines)
                if mol is None:
                    raise ValueError("The molecule was not written correctly")
                del mol2_file
        os.chdir(self.path)
        shutil.rmtree(f"{temp_dir}")
        tmp_obj.cleanup()

    
    def test_db2_generation(self):
        tmp_obj = tempfile.TemporaryDirectory()
        temp_dir = tmp_obj.name
        args = self.generate_mock_arguments([f'{self.path}/in_confgen.smi'],
                                            ['protonation', 'gen3d', 'test'], temp_dir)
        args.format = ['db2']        
        args.prefix = Path(temp_dir)

        cli.clean_data(args)
        # If the file was produced
        self.assertTrue(Path(f"{temp_dir}/db2/3,4-diclorophenol.db2").exists(),
                        "DB2 file was not created.")
        
        # If produce 2 conformers
        with open(f"{temp_dir}/db2/3,4-diclorophenol.db2") as db2_file:
            first_line = db2_file.readline()
            self.assertEqual(first_line.split()[7],'2',
                             "DB2 file was not created correctly.")   
            del db2_file
        
        os.chdir(self.path)
        shutil.rmtree(f"{temp_dir}")
        tmp_obj.cleanup()

    def test_db2writer_from_pregenerated_mol2(self):
        """Convert the fixed ZINC conformer archive without embedding."""

        mol2_path = self.path / "ZINCpg000027Y0hd.mol2.gz"
        with tarfile.open(mol2_path, "r:gz") as archive:
            mol2_file = archive.extractfile("ZINCpg000027Y0hd.mol2")
            self.assertIsNotNone(mol2_file)
            mol2_text = mol2_file.read().decode("ascii")

        mol2_blocks = [
            "@<TRIPOS>MOLECULE" + block
            for block in mol2_text.split("@<TRIPOS>MOLECULE")[1:]
        ]
        self.assertEqual(len(mol2_blocks), 1196)

        molecule = Chem.MolFromMol2Block(
            mol2_blocks[0], sanitize=True, removeHs=False
        )
        self.assertIsNotNone(molecule, "Could not read MOL2 topology")
        atom_count = molecule.GetNumAtoms()
        for mol2_block in mol2_blocks[1:]:
            lines = mol2_block.splitlines()
            atom_start = lines.index("@<TRIPOS>ATOM") + 1
            atom_end = lines.index("@<TRIPOS>BOND")
            coordinates = [
                tuple(map(float, line.split()[2:5]))
                for line in lines[atom_start:atom_end]
            ]
            self.assertEqual(len(coordinates), atom_count)
            conformer = Chem.Conformer(atom_count)
            for atom_index, xyz in enumerate(coordinates):
                conformer.SetAtomPosition(atom_index, xyz)
            molecule.AddConformer(conformer, assignId=True)

        topology = mol2writer.Mol2Writer(
            molecule, mol2_template=mol2_blocks[0]
        ).to_db2_topology(
            name="ZINCpg000027Y0hd",
            smiles="C#CCN(CCF)C(=O)[C@@H]1C[C@H](OC)CN1C(=O)[C@@H](C)OCC(C)C",
            longname="fake",
        )

        expected = (self.path / "ZINCpg000027Y0hd.db2").read_text()
        expected_lines = expected.splitlines()
        atom_records = [
            line.split() for line in expected_lines if line.startswith("A ")
        ]
        total_values = list(map(float, expected_lines[1].split()[1:]))
        solvation = SimpleNamespace(
            charge=[float(record[6]) for record in atom_records],
            polarSolv=[float(record[7]) for record in atom_records],
            apolarSolv=[float(record[8]) for record in atom_records],
            solv=[float(record[9]) for record in atom_records],
            surface=[float(record[10]) for record in atom_records],
            totalCharge=total_values[0],
            totalPolarSolv=total_values[1],
            totalApolarSolv=total_values[2],
            totalSolv=total_values[3],
            totalSurface=total_values[4],
        )
        molecule_data = mol2writer.Mol2Writer.with_db2_conformers(
            topology, molecule
        )
        observed_lines = write_db2(molecule_data, solvation).splitlines()

        self.assertEqual(len(observed_lines), len(expected_lines))
        for line_number, (observed, reference) in enumerate(
            zip(observed_lines, expected_lines), 1
        ):
            if observed == reference:
                continue
            # The MOL2 archive stores four decimal places, while the golden
            # DB2 was written from the original higher-precision coordinates.
            # Every non-coordinate record must therefore remain byte-exact;
            # only the last printed decimal of an X coordinate may differ.
            observed_fields = observed.split()
            reference_fields = reference.split()
            self.assertEqual(observed_fields[0], "X", f"DB2 line {line_number}")
            self.assertEqual(
                observed_fields[:4], reference_fields[:4], f"DB2 line {line_number}"
            )
            for observed_xyz, reference_xyz in zip(
                observed_fields[4:], reference_fields[4:]
            ):
                self.assertAlmostEqual(
                    float(observed_xyz),
                    float(reference_xyz),
                    delta=0.00011,
                    msg=f"DB2 line {line_number}",
                )

    def test_amsol(self):
        os.chdir(self.path)
        reference_dir = self.path / 'db2_zinc'

        def read_atom_charges(db2_path):
            charges = []
            with open(db2_path) as db2_file:
                for line in db2_file:
                    columns = line.split()
                    if columns and columns[0] == 'A':
                        charges.append((columns[1], columns[2], float(columns[6])))
            return charges

        with tempfile.TemporaryDirectory() as temp_dir:
            try:
                args = self.generate_mock_arguments(
                    [f'{self.path}/in_db2_zinc.txt'],
                    ['gen3d', 'test', 'no-stereoisomers'],
                    temp_dir,
                )
                args.format = ['db2']
                args.numconfs = 1
                args.prefix = Path(temp_dir)
                args.numcores = 4

                cli.clean_data(args)
                self.assertFalse(
                    (Path(temp_dir) / 'solv').exists(),
                    "AMSOLcpp should not create a legacy solv directory.",
                )

                reference_files = sorted(reference_dir.glob('*.db2'))
                self.assertTrue(reference_files, "No AMSOLcpp reference DB2 files found.")

                for reference_file in reference_files:
                    with self.subTest(file=reference_file.name):
                        generated_file = Path(temp_dir) / 'db2' / reference_file.name
                        self.assertTrue(
                            generated_file.exists(),
                            f"DB2 file was not created: {reference_file.name}",
                        )

                        expected = read_atom_charges(reference_file)
                        observed = read_atom_charges(generated_file)
                        self.assertEqual(
                            [(atom_id, atom_name) for atom_id, atom_name, _ in observed],
                            [(atom_id, atom_name) for atom_id, atom_name, _ in expected],
                            f"Atoms differ in {reference_file.name}",
                        )
                        charge_pairs = zip(expected, observed)
                        for expected_atom, observed_atom in charge_pairs:
                            atom_id, atom_name, expected_charge = expected_atom
                            observed_charge = observed_atom[2]
                            self.assertAlmostEqual(
                                observed_charge,
                                expected_charge,
                                delta=0.15,
                                msg=(f"Partial charge differs for atom {atom_id} "
                                     f"({atom_name}) in {reference_file.name}"),
                            )
            finally:
                os.chdir(self.path)
    
    def test_db2_sulfonamide(self):
        tmp_obj = tempfile.TemporaryDirectory()
        temp_dir = tmp_obj.name
        args = self.generate_mock_arguments([f'{self.path}/in_sulfonamide.smi'],
                                            ['gen3d', 'test'], temp_dir)
        args.format = ['db2']        
        args.prefix = Path(temp_dir)

        cli.clean_data(args)
        # If the file was produced
        self.assertTrue(Path(f"{temp_dir}/db2/N-Methylbenzenesulfonamide.db2").exists(),
                        "DB2 file was not created.")
        
        # If produce 1 conformer
        n_rigid = 0
        with open(f"{temp_dir}/db2/N-Methylbenzenesulfonamide.db2") as db2_file:
            for line in db2_file:
                if line.startswith('M '): n_rigid += 1
            del db2_file
        n_rigid /= 5 # 5 lines per rigid scaffold
        # Check if the two regioisomers were generated
        self.assertEqual(n_rigid, 2, 'DB2 file was not created correctly.')
        os.chdir(self.path)
        shutil.rmtree(f"{temp_dir}")
        tmp_obj.cleanup()
        
    def test_pdbqt_generation(self):
            try:
                import meeko
            except ImportError:
                print("""The Meeko program is not installed.
                      PDBQT options are not tested""")
                return
            tmp_obj = tempfile.TemporaryDirectory()
            temp_dir = tmp_obj.name
            args = self.generate_mock_arguments([f'{self.path}/in_pdbqt.smi'],
                                                ['protonation', 'gen3d', 'test'], temp_dir)
            args.format = ['pdbqt']
            args.prefix = Path(temp_dir)
            cli.clean_data(args)
            self.assertTrue(Path(f"{temp_dir}/pdbqt/salicylic_acid.pdbqt").exists(),
                            "PDBQT file was not created.")

            with open(f"{temp_dir}/pdbqt/salicylic_acid.pdbqt") as pdbqt_file:
                lines = pdbqt_file.readlines()
                del pdbqt_file
            if lines[-1] == '\n': lines.pop(-1)   
            
            self.assertEqual(lines[0],"REMARK SMILES O=C([O-])c1ccccc1O\n",
                             "PDBQT file was not created correctly.")
            
            self.assertEqual(lines[-1],"TORSDOF 2\n",
                             "PDBQT file was not created correctly.")
            
            os.chdir(self.path)
            shutil.rmtree(temp_dir)
            tmp_obj.cleanup()
    
    @unittest.skipIf(OS == "Windows",
                     "Skipping SLURM shell-script test on Windows.")
    def test_batch(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args, parser = parsers.parseArguments([], batch_mode=True)
            applied_flags = ['protonation', 'tautomers', 'gen3d', 'test', 'no-neutralize', 'no-stereoisomers']

            # Generate arguments
            args = self.generate_mock_arguments([f'{self.path}/in_data100.txt'],
                                                applied_flags, temp_dir)
            args.prefix = Path(temp_dir)
            args.proj_name = 'dummy_output'
            args.partition = None
            args.mem = None
            args.whole_node = False
            args.whole_node_cores = 1
            args.max_jobs = 2
            args.lines = 50
            args.timelimit = 96

            # Run batch submission
            Split_Submit_jobs(args, parser)

            batch_dir = Path(temp_dir) / 'in_data100'
            os.chdir(batch_dir)

            # Check for required files
            required_files = ['submit_msani.sh', 'input.data', 'input.offsets']
            for file in required_files:
                with self.subTest(file=file):
                    self.assertTrue(os.path.exists(file),
                                    f"{file} was not created.")

            # Validate submit_msani.sh content
            expected_template = [
                '#!/bin/bash\n',
                '#SBATCH -A dummy_output\n',
                '\n',
                '#SBATCH -n 1\n',
                '#SBATCH -J msani_3d\n',
                '#SBATCH -t 96:00:00\n',
                '#SBATCH --mail-type=FAIL\n'
            ]

            with open('submit_msani.sh', 'r') as f:
                contents = f.read()
                file_contents = contents.splitlines(keepends=True)
                self.assertEqual(file_contents[:7], expected_template,
                                 "submit_msani.sh header is incorrect.")
                # No memory request by default: the cluster's per-core share applies.
                self.assertNotIn('--mem', contents)
                self.assertNotIn('MEMORY_LIMIT', contents)
                self.assertIn('#SBATCH --mail-type=FAIL\n\nexport MSANI_CONFIG=', contents)

                self.assertIn('dd if=input.data', contents)
                self.assertIn('-i "$smiles_file" -j 1', contents)
                self.assertIn('sort -zV', contents)
                self.assertIn('in/processed/processed.smi', contents)
                self.assertIn('in/removed/removed.smi', contents)
                with self.subTest(msg="Checking applied flags"):
                    for flag in applied_flags:
                        self.assertIn(f'--{flag}', contents)
            subprocess.run(['bash', '-n', 'submit_msani.sh'], check=True)
            os.chdir(self.path)

    @unittest.skipIf(OS == "Windows",
                     "Skipping SLURM shell-script test on Windows.")
    def test_batch_explicit_memory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            args, parser = parsers.parseArguments(['--mem', '4G'], batch_mode=True)
            self.assertEqual(args.mem, '4G')
            batch_args = self.generate_mock_arguments([f'{self.path}/in_data100.txt'],
                                                      ['test'], temp_dir)
            batch_args.prefix = Path(temp_dir)
            batch_args.proj_name = None
            batch_args.partition = None
            batch_args.mem = args.mem
            batch_args.whole_node = False
            batch_args.whole_node_cores = 1
            batch_args.max_jobs = 2
            batch_args.lines = 50
            batch_args.timelimit = 1

            try:
                Split_Submit_jobs(batch_args, parser)
                contents = (Path(temp_dir) / 'in_data100' / 'submit_msani.sh').read_text()
            finally:
                os.chdir(self.path)
            self.assertIn('#SBATCH --mem=4G\n', contents)
            # --mem configures the submission; it is not an msani flag.
            self.assertNotIn(' --mem', contents.replace('#SBATCH --mem=4G', ''))

    def test_batch_memory_from_job_config(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            job_config = Path(temp_dir) / 'job.yaml'
            job_config.write_text('mem: 4000\n')
            args, _ = parsers.parseArguments(['--config', str(job_config)], batch_mode=True)
            self.assertEqual(args.mem, '4000')
            # An integer from YAML is validated like a command-line value.
            job_config.write_text('mem: 0\n')
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                parsers.parseArguments(['--config', str(job_config)], batch_mode=True)

    def test_default_job_memory(self):
        from msani import batchmode

        config_text = 'DefMemPerNode           = UNLIMITED\nMaxArraySize            = 1001\n'
        low = 'PartitionName=low Default=NO DefMemPerCPU=1000 MaxMemPerNode=UNLIMITED'
        main = 'PartitionName=main Default=YES DefMemPerNode=UNLIMITED MaxMemPerNode=UNLIMITED'
        cases = [
            # (partition, cluster-wide config, expected MB)
            (None, config_text, math.inf),
            (None, 'DefMemPerCPU            = 2700\n', 2700),
            ('low', config_text, 1000),
            ('main', 'DefMemPerNode           = 1500\n', 1500),
            # A job may land on either partition, so the smaller default counts.
            ('main,low', 'DefMemPerCPU            = 2700\n', 1000),
            (None, 'MaxArraySize            = 1001\n', math.inf),
            # 0 means no limit, like UNLIMITED, and must not trigger a warning.
            (None, 'DefMemPerCPU            = 0\n', math.inf),
            ('zero', 'DefMemPerCPU            = 2700\n', 2700),
        ]
        for partition, cluster, expected in cases:
            def scontrol(*arguments, cluster=cluster):
                if arguments == ('show', 'config'):
                    return cluster
                if arguments == ('show', 'partition', '--oneliner'):
                    return f'{low}\n{main}\n'
                zero = 'PartitionName=zero Default=NO DefMemPerCPU=0'
                return {'low': low, 'main': main, 'zero': zero}[arguments[2]]

            with self.subTest(partition=partition, cluster=cluster):
                with patch('msani.batchmode._scontrol', side_effect=scontrol):
                    self.assertEqual(batchmode.default_job_memory_mb(partition), expected)

        # Without SLURM, or with a failing scontrol, the check stays silent.
        for error in (FileNotFoundError('scontrol'),
                      subprocess.CalledProcessError(1, 'scontrol'),
                      subprocess.TimeoutExpired('scontrol', 10)):
            with self.subTest(error=type(error).__name__):
                with patch('msani.batchmode.subprocess.run', side_effect=error):
                    self.assertIsNone(batchmode.default_job_memory_mb('main'))

    def test_large_3d_jobs_need_confirmation(self):
        from msani import batchmode

        def confirm(gen3d, lines, answer=AssertionError('no prompt expected'),
                    formats=('db2.tgz',), yes=False):
            args = SimpleNamespace(gen3d=gen3d, lines=lines, format=list(formats), yes=yes)
            with (
                patch('builtins.input', side_effect=[answer]) as prompt,
                contextlib.redirect_stdout(io.StringIO()) as output,
            ):
                return batchmode.confirm_large_3d_jobs(args), prompt.called, output.getvalue()

        # 2D jobs and 3D jobs within one read chunk are submitted without asking.
        for gen3d, lines in ((False, 100_000), (True, 200), (True, 10_000)):
            with self.subTest(gen3d=gen3d, lines=lines):
                self.assertEqual(confirm(gen3d, lines), (True, False, ''))

        for answer, expected in (('y', True), (' YES ', True), ('n', False),
                                 ('', False), (EOFError(), False)):
            with self.subTest(answer=answer):
                confirmed, asked, output = confirm(True, 10_001, answer)
                self.assertEqual((confirmed, asked), (expected, True))
                self.assertIn('the db2.tgz archive ', output)

        # --yes still shows the warning but does not ask.
        confirmed, asked, output = confirm(True, 10_001, yes=True)
        self.assertEqual((confirmed, asked), (True, False))
        self.assertIn('the db2.tgz archive ', output)
        self.assertIn('fewer than 5,000 lines per job', output)
        self.assertTrue(parsers.parseArguments(['-y'], batch_mode=True)[0].yes)

        # Only the archive formats are rewritten after every chunk.
        for formats in (['db2'], ['sdf', 'mol2', 'pdbqt', 'oeb'], []):
            with self.subTest(formats=formats):
                self.assertEqual(confirm(True, 100_000, formats=formats), (True, False, ''))
        for formats, named in ((['sdf', 'oeb.lib'], 'the oeb.lib archive '),
                               (['oeb.lib', 'db2.tgz'], 'the db2.tgz and oeb.lib archives ')):
            with self.subTest(formats=formats):
                confirmed, asked, output = confirm(True, 100_000, 'y', formats)
                self.assertEqual((confirmed, asked), (True, True))
                self.assertIn(named, output)

        # Declining stops before anything is staged or submitted.
        args, parser = parsers.parseArguments(['-3d', '-l', '20000'], batch_mode=True)
        args.input_files = ['missing.smi']
        with (
            patch('builtins.input', return_value='n'),
            patch('msani.batchmode.default_job_memory_mb', return_value=None),
            patch('msani.batchmode.subprocess.run',
                  side_effect=AssertionError('nothing may run after declining')),
            contextlib.redirect_stdout(io.StringIO()) as output,
        ):
            batchmode.Split_Submit_jobs(args, parser)
        self.assertIn('Nothing was submitted', output.getvalue())

    def test_batch_retry(self):
        from msani import batchmode

        self.assertEqual(batchmode._array_spec([7, 1, 2, 3, 9, 10, 3]), '1-3,7,9-10')

        def make_batch(root, name, n_jobs, locked, whole_node_cores=None, memory=None):
            batch_dir = Path(root) / name
            batch_dir.mkdir()
            script = '#!/bin/bash\n'
            if memory:
                script += f'#SBATCH --mem={memory}\n'
            if whole_node_cores:
                script += f'START_IDX=$(( TASK_ID * {whole_node_cores} ))\n'
            (batch_dir / 'submit_msani.sh').write_text(script)
            (batch_dir / 'input.data').write_text('C\n' * n_jobs)
            (batch_dir / 'input.offsets').write_text(
                ''.join(f'{2 * index}\n' for index in range(n_jobs + 1)))
            for job in locked:
                (batch_dir / f'in{job:04d}.lock').write_text('')
            return batch_dir

        def retry(batch_dirs, squeue_lines, extra_flags=(), squeue_error=None,
                  configuration=None):
            argv = ['--retry', *map(str, batch_dirs), '-mj', '50', *extra_flags]
            defaults, sources = parsers.load_defaults()
            defaults = {**defaults, **(configuration or {})}
            with patch('msani.io.parsers.load_defaults', return_value=(defaults, sources)):
                args, parser = parsers.parseArguments(argv, batch_mode=True)
            submissions = []

            def run_command(command, **kwargs):
                if command[0] == 'squeue':
                    self.assertIn('--me', command)
                    if squeue_error is not None:
                        raise squeue_error
                    return SimpleNamespace(stdout='\n'.join(squeue_lines), returncode=0)
                self.assertEqual(command[0], 'sbatch')
                submissions.append((command, Path(kwargs['cwd']).name))
                return SimpleNamespace(returncode=0)

            with (
                patch('msani.batchmode.subprocess.run', side_effect=run_command),
                contextlib.redirect_stdout(io.StringIO()) as output,
            ):
                batchmode.retry_jobs(args, parser, argv)
            return submissions, output.getvalue()

        with tempfile.TemporaryDirectory() as temp_dir:
            batch = make_batch(temp_dir, 'batch', 10, [1, 2, 3, 6, 8])
            other = make_batch(temp_dir, 'other', 4, [])
            squeue = [
                f'900_2|{batch}',          # running
                f'900_8|{batch}/',         # pending
                f'901_6|{other}',          # same task ID, different folder
                '902|/somewhere/else',     # unrelated job
            ]

            with self.subTest(msg='Active tasks are left alone'):
                submissions, output = retry([batch, other], squeue)
                self.assertEqual(submissions, [
                    (['sbatch', '--array=1,3,6%50', 'submit_msani.sh'], 'batch'),
                ])
                self.assertIn('5 of 10 jobs are unfinished', output)
                self.assertIn('array tasks 2,8', output)
                self.assertIn('no lock files left', output)
                self.assertIn('Resubmitted 3 jobs in total', output)

            with self.subTest(msg='Explicit time limit and memory replace the script settings'):
                submissions, _ = retry([batch], [], ['-tl', '5', '--mem', '8G'])
                self.assertEqual(submissions, [
                    (['sbatch', '--array=1-3,6,8%50', '--time=5:00:00', '--mem=8G',
                      'submit_msani.sh'], 'batch'),
                ])

            # A typed value is applied even when it equals the current default.
            default_time = parsers.parseArguments([], batch_mode=True)[0].timelimit
            with self.subTest(msg='Options equal to the default still apply'):
                submissions, _ = retry([batch], [], [f'--timelimit={default_time}'])
                self.assertEqual(submissions[0][0], [
                    'sbatch', '--array=1-3,6,8%50', f'--time={default_time}:00:00',
                    'submit_msani.sh'])
                submissions, _ = retry([batch], [], ['--mem', '8G'],
                                       configuration={'SLURM_MEMORY': '8G'})
                self.assertEqual(submissions[0][0], [
                    'sbatch', '--array=1-3,6,8%50', '--mem=8G', 'submit_msani.sh'])

            with self.subTest(msg='SLURM_MEMORY from the configuration applies'):
                submissions, _ = retry([batch], [], configuration={'SLURM_MEMORY': '8G'})
                self.assertEqual(submissions[0][0], [
                    'sbatch', '--array=1-3,6,8%50', '--mem=8G', 'submit_msani.sh'])

            with self.subTest(msg='SLURM_MEMORY does not replace the memory of the batch'):
                large = make_batch(temp_dir, 'large', 10, [9], memory='16G')
                submissions, _ = retry([large], [], configuration={'SLURM_MEMORY': '4G'})
                self.assertEqual(submissions[0][0],
                                 ['sbatch', '--array=9%50', 'submit_msani.sh'])
                # A typed --mem still does, in either direction.
                for memory in ('32G', '4G'):
                    submissions, _ = retry([large], [], ['--mem', memory],
                                           configuration={'SLURM_MEMORY': '4G'})
                    self.assertEqual(submissions[0][0], [
                        'sbatch', '--array=9%50', f'--mem={memory}', 'submit_msani.sh'])

            with self.subTest(msg='Account and partition can be changed'):
                submissions, output = retry([batch], [], ['-A', 'proj', '--partition', 'gpu'])
                self.assertEqual(submissions[0][0], [
                    'sbatch', '--array=1-3,6,8%50', '--account=proj', '--partition=gpu',
                    'submit_msani.sh'])
                self.assertNotIn('are ignored', output)

            with self.subTest(msg='A per-job YAML counts as given'):
                job_config = Path(temp_dir) / 'retry.yaml'
                job_config.write_text(f'timelimit: {default_time}\npartition: gpu\n')
                submissions, _ = retry([batch], [], ['--config', str(job_config)])
                self.assertEqual(submissions[0][0], [
                    'sbatch', '--array=1-3,6,8%50', '--partition=gpu',
                    f'--time={default_time}:00:00', 'submit_msani.sh'])

            with self.subTest(msg='Other options are reported as ignored'):
                submissions, output = retry([batch], [], ['-l', '50', '--gen3d', '-A', 'none'])
                self.assertEqual(submissions[0][0],
                                 ['sbatch', '--array=1-3,6,8%50', 'submit_msani.sh'])
                self.assertIn('so these are ignored: --gen3d, --lines_per_job.', output)
                self.assertIn('--projectName cannot be unset', output)

            with self.subTest(msg='Dry run'):
                submissions, output = retry([batch], [], ['--test'])
                self.assertEqual(submissions, [])
                self.assertIn('sbatch --array=1-3,6,8%50 submit_msani.sh', output)

            # Without a reliable answer from squeue nothing is resubmitted.
            for error, lines in ((FileNotFoundError('squeue'), []),
                                 (subprocess.CalledProcessError(1, 'squeue'), []),
                                 (None, [f'900_[1-3%50]|{batch}'])):
                with self.subTest(msg='squeue cannot tell', error=error, lines=lines):
                    submissions, output = retry([batch], lines, squeue_error=error)
                    self.assertEqual(submissions, [])
                    self.assertIn('could not check with squeue', output)

            with self.subTest(msg='Whole-node tasks cover several jobs'):
                node = make_batch(temp_dir, 'node', 10, [0, 1, 5, 9], whole_node_cores=4)
                # Task 1 (jobs 4-7) is still running; tasks 0 and 2 are retried.
                # A configured SLURM_MEMORY is left out without comment.
                submissions, output = retry([node], [f'903_1|{node}'],
                                            configuration={'SLURM_MEMORY': '8G'})
                self.assertEqual(submissions[0][0],
                                 ['sbatch', '--array=0,2%50', 'submit_msani.sh'])
                self.assertNotIn('--mem is ignored', output)
                submissions, output = retry([node], [f'903_1|{node}'], ['--mem', '8G'])
                self.assertEqual(submissions, [
                    (['sbatch', '--array=0,2%50', 'submit_msani.sh'], 'node'),
                ])
                self.assertIn('Resubmitting 3 jobs as 2 array tasks', output)
                self.assertIn('--mem is ignored', output)

            with self.subTest(msg='Folders that cannot be retried'):
                cleaned = make_batch(temp_dir, 'cleaned', 4, [1])
                (cleaned / 'input.offsets').unlink()
                stray = make_batch(temp_dir, 'stray', 4, [7])
                plain = Path(temp_dir) / 'plain'
                plain.mkdir()
                submissions, output = retry(
                    [cleaned, stray, plain, Path(temp_dir) / 'missing'], [])
                self.assertEqual(submissions, [])
                self.assertIn('staged input', output)
                self.assertIn('do not match the 4 jobs', output)
                self.assertIn('not created by msani_batch', output)
                self.assertIn('not a folder', output)

        # A resubmitted whole-node task skips the chunks that already succeeded.
        self.assertIn('[ -f "${log_prefix}.lock" ] || return 0',
                      batchmode.slurm_script_whole_node)

    def test_batch_memory_validation(self):
        self.assertIsNone(parsers.slurm_memory('none'))
        self.assertEqual(parsers.slurm_memory('2500M'), '2500M')
        with self.assertRaises(argparse.ArgumentTypeError):
            parsers.slurm_memory('lots')

    @unittest.skipIf(OS == "Windows",
                     "Skipping SLURM shell-script test on Windows.")
    def test_batch_whole_node(self):
        """Test whole-node mode: header uses tetralith partition + nodes/ntasks,
        and the script body contains the chunked for-loop with & and wait."""
        with tempfile.TemporaryDirectory() as temp_dir:
            args, parser = parsers.parseArguments([], batch_mode=True)
            applied_flags = ['protonation', 'tautomers', 'gen3d', 'test', 'no-neutralize', 'no-stereoisomers']

            # Generate arguments — 100 lines / 50 per job = 2 jobs
            # whole_node_cores=2 → ceil(2/2) = 1 array task
            args = self.generate_mock_arguments([f'{self.path}/in_data100.txt'],
                                                applied_flags, temp_dir)
            args.prefix = Path(temp_dir)
            args.proj_name = 'dummy_output'
            args.partition = 'tetralith'
            args.whole_node = True
            args.whole_node_cores = 2
            args.max_jobs = 2
            args.lines = 50
            args.timelimit = 96

            # Run batch submission
            Split_Submit_jobs(args, parser)

            batch_dir = Path(temp_dir) / 'in_data100'
            os.chdir(batch_dir)

            # Check for required files
            required_files = ['submit_msani.sh', 'input.data', 'input.offsets']
            for file in required_files:
                with self.subTest(file=file):
                    self.assertTrue(os.path.exists(file),
                                    f"{file} was not created.")

            # Validate submit_msani.sh content
            with open('submit_msani.sh', 'r') as f:
                contents = f.read()
                lines = contents.splitlines(keepends=True)

            # --- Header checks ---
            expected_header_lines = [
                '#!/bin/bash\n',
                '#SBATCH -A dummy_output\n',
                '#SBATCH --partition=tetralith\n',
                '#SBATCH --nodes=1\n',
                '#SBATCH --ntasks=2\n',
                '#SBATCH -J msani_3d\n',
                '#SBATCH -t 96:00:00\n',
                '#SBATCH --mail-type=FAIL\n',
            ]
            with self.subTest(msg="Checking whole-node header"):
                self.assertEqual(lines[:8], expected_header_lines,
                                 "submit_msani.sh whole-node header is incorrect.")

            # --- Script body checks ---
            with self.subTest(msg="Checking chunked for-loop"):
                self.assertIn('START_IDX=$(( TASK_ID * 2 ))', contents,
                              "START_IDX calculation missing or incorrect.")
                self.assertIn('END_IDX=$(( START_IDX + 2 - 1 ))', contents,
                              "END_IDX calculation missing or incorrect.")
                self.assertIn('for i in $(seq $START_IDX $END_IDX); do', contents,
                              "Chunked for-loop missing.")
                self.assertIn('dd if=input.data', contents)

            with self.subTest(msg="Checking background & operator"):
                self.assertIn(' &', contents,
                              "Background '&' operator missing from script.")

            with self.subTest(msg="Checking wait command"):
                self.assertIn('wait "$pid"', contents,
                              "'wait' command missing from script.")

            subprocess.run(['bash', '-n', 'submit_msani.sh'], check=True)
            os.chdir(self.path)

    def clear_temp_txt(self, temp_dir: str):
        for path in Path(temp_dir).glob("*.txt"):
            path.unlink()

    def test_metal_modes(self):
        """--metal connects dissociated complexes before every other step.
        Metal rows equal the module's reference outputs, records that cannot
        be prepared go to the metal error file, and 'off' changes nothing."""
        for mode in ('strict', 'soft', 'off'):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as temp_dir:
                args = self.generate_mock_arguments([f'{self.path}/in_organometalics.smi'],
                                                    ['test'], temp_dir)
                args.metal = mode
                cli.clean_data(args)
                output = Path(temp_dir) / 'dummy_output_clean.txt'
                self.compareFiles(output, self.path / f'out_metal_msani_{mode}.smi')
                errors = Path(temp_dir) / 'dummy_output_metal_error.smi'
                if mode == 'off':
                    self.assertFalse(errors.exists())
                    continue
                self.compareFiles(errors, self.path / 'out_metal_msani_error.smi')
                reference = (self.path / f'out_metal_{mode}.smi').read_text().splitlines()
                names = {line.split()[1] for line in reference}
                produced = output.read_text().splitlines()
                self.assertEqual([line for line in produced if line.split()[1] in names],
                                 reference)

    def test_metal_strict_tie_is_logged_as_warning(self):
        """Keeping one of several tied structures is a warning, routine notes
        are info, and the returned frame keeps its own columns."""
        from msani.api import Msani
        df = DataFrame({'smiles': ['[Ti+4].[Cl-].[Cl-].[cH-]1cccc1.[cH-]1cccc1', 'CCO'],
                        'ids': ['titanocene', 'ethanol']})
        with self.assertLogs('msani', level='INFO') as logs:
            out = Msani(metal='strict').run(df)
        self.assertEqual(list(out['ids']), ['titanocene', 'ethanol'])
        self.assertEqual(list(out.columns), ['smiles', 'ids', 'mol'])
        tie = [r.levelname for r in logs.records
               if 'equivalent binding options tied' in r.getMessage()]
        repairs = [r.levelname for r in logs.records
                   if 'protonation repairs applied' in r.getMessage()]
        self.assertEqual(tie, ['WARNING'])
        self.assertEqual(repairs, ['INFO'])

    def test_metal_arguments(self):
        """--metal defaults to strict. Batch jobs receive it, but each writes
        its own metal error file for the cleanup to merge."""
        self.assertEqual(parsers.parseArguments([]).metal, 'strict')
        args, parser = parsers.parseArguments(
            ['--metal', 'soft', '--metal_error_file', 'errors.smi',
             '--metal_max_variants', '4'], batch_mode=True)
        flags = parse_flags_single_job(args, parser)
        self.assertIn("--metal 'soft'", flags)
        self.assertIn("--metal_max_variants '4'", flags)
        self.assertNotIn('metal_error_file', flags)
        self.assertIn("'in*_metal_error*' in/removed/metal_error.smi", cleanup_script)
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            parsers.parseArguments(['--metal_max_variants', '0'])

    def compare_relative(self, newfile: str, goldenfile: str):
        # Read the files into dataframes
        df1 = read_csv(newfile, header=None, sep=r'\s+')
        df2 = read_csv(goldenfile, header=None, sep=r'\s+')

        # Extract the first column from both dataframes
        column1_df1 = df1.iloc[:, 0]
        column1_df2 = df2.iloc[:, 0]

        # Convert the first column of df1 and df2 into sets
        set1 = set(column1_df1)
        set2 = set(column1_df2)
        # Check if the sets are equal
        self.assertEqual(set1, set2, "Files' contents differ")

    @staticmethod
    def remove_temp_text_files(temp_dir):
        for text_file in Path(temp_dir).glob('*.txt'):
            text_file.unlink()

    def compareFiles(self, newfile: str, goldenfile: str):
        """Compare text outputs, ignoring only Windows versus Unix newlines."""
        with open(goldenfile, 'rb') as goldenFile, open(newfile, 'rb') as newFile:
            
            goldenfile_content = goldenFile.read().replace(b'\r\n', b'\n')
            newFile_content = newFile.read().replace(b'\r\n', b'\n')
            # Assert that the contents are the same
            self.assertEqual(goldenfile_content, newFile_content, "Files' contents differ")

    def generate_mock_arguments(self, in_files: list, modes: list, temp_dir: tempfile.TemporaryDirectory):
        """Build test arguments from the production parser's current defaults."""
        args = parsers.parseArguments([])
        args.input_files = in_files
        args.prefix = Path(temp_dir) / 'dummy_output'
        args.max_isomers = 16

        for mode in modes:
            if mode in {'unwanted', 'custom'}:
                continue
            if mode.startswith('no-'):
                setattr(args, mode.removeprefix('no-').replace('-', '_'), False)
            else:
                setattr(args, mode.replace('-', '_'), True)
        return args
        

class TestRigidPart(unittest.TestCase):
    SMILES = 'N(S(=O)(=O)[O-])(S(=O)(=O)[O-])S(=O)(=O)[O-]'

    def test_carbon_free_alignment(self):
        mol = Chem.MolFromSmiles(self.SMILES)
        parts, label = utils.find_rigid_part(mol)
        self.assertEqual(label, 'Two_nonH')
        self.assertEqual(len(parts), 1)
        self.assertEqual(len(parts[0]), 2)
        self.assertIsNotNone(mol.GetBondBetweenAtoms(*parts[0]))

    def test_existing_rule_priority(self):
        for smiles, expected in [('CCO', 'Two_random_C'), ('CO', 'One_C_with_nonH')]:
            with self.subTest(smiles=smiles):
                _, label = utils.find_rigid_part(Chem.MolFromSmiles(smiles))
                self.assertEqual(label, expected)

    def test_unmatched_explicit_alignment_stays_unmatched(self):
        parts, label = utils.find_rigid_part(
            Chem.MolFromSmiles(self.SMILES), Chem.MolFromSmarts('CC'))
        self.assertEqual(parts, [])
        self.assertIsNone(label)

    # Xtal-like ligand: benzene + linker + furan
    BENZYL_FURAN = 'c1ccccc1CCc1ccco1'

    def test_rigid_exclude_removes_ring_system(self):
        mol = Chem.MolFromSmiles(self.BENZYL_FURAN)
        parts, _ = utils.find_rigid_part(mol)
        self.assertEqual(len(parts), 2)
        parts, label = utils.find_rigid_part(mol, exclude_alignment=utils.parse_rigid_exclude(['c1ccoc1']))
        self.assertEqual(len(parts), 1)
        self.assertEqual({mol.GetAtomWithIdx(i).GetSymbol() for i in parts[0]}, {'C'})
        self.assertEqual(len(parts[0]), 6)
        self.assertIsNone(label)

    def test_rigid_exclude_any_overlap_and_multiple_patterns(self):
        # Fused benzofuran shares atoms with furan, so the whole system is excluded
        mol = Chem.MolFromSmiles('c1ccc2occc2c1CCc1ccsc1')
        parts, _ = utils.find_rigid_part(mol, exclude_alignment=utils.parse_rigid_exclude('o1cccc1'))
        self.assertEqual([len(part) for part in parts], [5])
        parts, _ = utils.find_rigid_part(mol, exclude_alignment=utils.parse_rigid_exclude(['o1cccc1', 'c1ccsc1']))
        self.assertEqual(parts, [])

    def test_rigid_exclude_no_fallback_when_all_rings_excluded(self):
        parts, label = utils.find_rigid_part(
            Chem.MolFromSmiles('CCc1ccco1'), exclude_alignment=utils.parse_rigid_exclude(['c1ccoc1']))
        self.assertEqual(parts, [])
        self.assertIsNone(label)

    def test_rigid_exclude_acyclic_rule_skips_excluded_atoms(self):
        mol = Chem.MolFromSmiles('CCO')
        parts, label = utils.find_rigid_part(mol, exclude_alignment=utils.parse_rigid_exclude(['[CH3]']))
        self.assertEqual(label, 'One_C_with_nonH')
        self.assertNotIn(0, parts[0])

    def test_rigid_exclude_with_requested_alignment(self):
        mol = Chem.MolFromSmiles('c1ccccc1Cc1ccccc1C(=O)O')
        request = Chem.MolFromSmarts('c1ccccc1')
        parts, _ = utils.find_rigid_part(mol, request)
        self.assertEqual(len(parts), 2)
        parts, _ = utils.find_rigid_part(mol, request, utils.parse_rigid_exclude(['cC(=O)O']))
        self.assertEqual(len(parts), 1)
        self.assertNotIn(12, parts[0])  # ring carbon bearing the acid

    def test_rigid_exclude_invalid_pattern(self):
        with self.assertRaises(ValueError):
            utils.parse_rigid_exclude(['c1cc[oops'])
        self.assertIsNone(utils.parse_rigid_exclude(None))

    def test_rigid_exclude_sampling_skips_molecule(self):
        generator = ConformerGenerator('CCc1ccco1', exclude_alignment=utils.parse_rigid_exclude(['c1ccoc1']))
        with patch('msani.conformers.conformers.log_error') as log_error:
            generator.conf_sampling(numConfs=30)
        log_error.assert_called_once()
        self.assertEqual(generator.atom_maps, [])

    def test_rigid_exclude_db2_blocks(self):
        def count_rigid_blocks(**kwargs):
            db2 = ConformerGenerator(self.BENZYL_FURAN, name='benzyl_furan', **kwargs).to_db2(numConfs=100, as_string=True)
            return sum(line.startswith('M ') for line in db2.splitlines()) / 5  # 5 lines per rigid scaffold
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as temp_dir:
            os.chdir(temp_dir)
            try:
                self.assertEqual(count_rigid_blocks(), 2)
                self.assertEqual(count_rigid_blocks(exclude_alignment=utils.parse_rigid_exclude(['c1ccoc1'])), 1)
            finally:
                os.chdir(cwd)

    def test_rigid_exclude_cli_and_batch_flags(self):
        args, parser = parsers.parseArguments(
            ['--rigid_exclude', 'c1ccoc1', '[#6]1:[#6]:[#6]:[#16]:[#6]:1'], batch_mode=True)
        self.assertEqual(args.rigid_exclude, ['c1ccoc1', '[#6]1:[#6]:[#6]:[#16]:[#6]:1'])
        flags = parse_flags_single_job(args, parser)
        self.assertIn("--rigid_exclude c1ccoc1 '[#6]1:[#6]:[#6]:[#16]:[#6]:1'", flags)

    def test_carbon_free_sampling(self):
        for mode in ('fixed', 'random', 'ignoretorlib'):
            with self.subTest(mode=mode):
                generator = ConformerGenerator(self.SMILES, mode=mode)
                generator.conf_sampling(numConfs=30, ignoreTorlib=mode == 'ignoretorlib')
                self.assertTrue(generator.atom_maps)
                self.assertTrue(generator.conf_sampled)
                self.assertGreater(generator.ring_confs[0].GetNumConformers(), 0)


@unittest.skipUnless(CPP_AVAILABLE, 'requires the C++ sampling extension')
class TestEmbeddingFallbacks(unittest.TestCase):
    """The srETKDGv3 -> ETKDGv3 -> Open Babel chain must survive a sampler that raises."""

    # trans-cyclopentane-1,2-diamine, mono-protonated: RDKit's BFGS minimiser
    # gives up on this one with "bad direction in linearSearch".
    SMILES = 'N[C@H]1CCC[C@H]1[NH3+]'

    def test_sampler_exception_reaches_babel_fallback(self):
        generator = ConformerGenerator(self.SMILES, name='diaminocyclopentane', pre_embed=True)
        with patch('msani.conformers.conformers.cpp_sampler.embed_multiple_confs',
                   side_effect=RuntimeError('bad direction in linearSearch')), \
             patch.object(ConformerGenerator, '_embed_smiles_babel') as babel:
            generator._embed_smiles_rdkit()
        babel.assert_called_once()


class TestInitialEmbedderSelection(unittest.TestCase):
    """srETKDGv3 is the default; ETKDGv4 is opt-in through MSANI_EMBEDDER."""

    MODERN = SimpleNamespace(EMBEDDING_PRESETS=('etkdgv3', 'etkdgv4', 'etkdgv4-ic', 'sretkdgv3'))
    LEGACY = SimpleNamespace(EMBEDDING_PRESETS=('etkdgv3', 'sretkdgv3'))

    def select(self, module, embedder=None):
        environment = {} if embedder is None else {'MSANI_EMBEDDER': embedder}
        with patch.object(conformers, 'cpp_sampler', module, create=True), \
                patch.object(conformers, 'CPP_AVAILABLE', True), \
                patch.dict(os.environ, environment):
            if embedder is None:
                os.environ.pop('MSANI_EMBEDDER', None)
            return conformers._modern_embedder()

    def test_default_is_sretkdgv3(self):
        # None selects the srETKDGv3 chain, whatever the extension supports.
        self.assertIsNone(self.select(self.MODERN))
        self.assertIsNone(self.select(self.LEGACY))
        self.assertIsNone(self.select(SimpleNamespace()))
        self.assertEqual(conformers._DEFAULT_EMBEDDER, 'sretkdgv3')

    def test_environment_override(self):
        self.assertEqual(self.select(self.MODERN, 'ETKDGv4'), 'etkdgv4')
        self.assertEqual(self.select(self.MODERN, 'etkdgv4-ic'), 'etkdgv4-ic')
        self.assertIsNone(self.select(self.MODERN, 'srETKDGv3'))
        self.assertIsNone(self.select(self.LEGACY, 'sretkdgv3'))
        with self.assertRaises(RuntimeError):
            self.select(self.LEGACY, 'etkdgv4-ic')
        with self.assertRaises(ValueError):
            self.select(self.MODERN, 'etkdgv5')

    def test_etkdgv4_warns_once_that_it_is_experimental(self):
        for embedder in ('etkdgv4', 'etkdgv4-ic'):
            with self.subTest(embedder=embedder), \
                    patch.object(conformers, '_experimental_embedder_warned', False), \
                    patch('builtins.print') as printed:
                with self.assertLogs('msani', level='WARNING') as logged:
                    conformers._warn_experimental_embedder(embedder)
                    conformers._warn_experimental_embedder(embedder)
                self.assertEqual(len(logged.output), 1)
                self.assertIn(f'{embedder} is experimental', logged.output[0])
                printed.assert_called_once()

    @unittest.skipUnless(conformers.CPP_AVAILABLE, 'C++ extension not available')
    def test_direct_generator_warns_only_for_etkdgv4(self):
        if 'etkdgv4-ic' not in conformers.cpp_sampler.EMBEDDING_PRESETS:
            self.skipTest('extension built without ETKDGv4')
        with patch.object(conformers, '_warn_experimental_embedder') as warn:
            with patch.dict(os.environ, {'MSANI_EMBEDDER': 'etkdgv4-ic'}):
                ConformerGenerator('CCO', 'ethanol')
            warn.assert_called_once_with('etkdgv4-ic')
            warn.reset_mock()
            # The default embedder, and a worker given the name by its parent, stay quiet.
            with patch.dict(os.environ, {'MSANI_EMBEDDER': 'sretkdgv3'}):
                ConformerGenerator('CCO', 'ethanol')
                ConformerGenerator('CCO', 'ethanol', embedder='etkdgv4-ic')
            warn.assert_not_called()

    @unittest.skipUnless(conformers.CPP_AVAILABLE, 'C++ extension not available')
    def test_extension_presets_embed(self):
        for preset in conformers.cpp_sampler.EMBEDDING_PRESETS:
            if preset not in ('sretkdgv3', 'etkdgv4', 'etkdgv4-ic'):
                continue
            with self.subTest(preset=preset):
                mol = Chem.AddHs(Chem.MolFromSmiles('CC(C)Cc1ccc(cc1)C(C)C(=O)O'))
                result = conformers.cpp_sampler.embed_multiple_confs(
                    mol, 4, {'preset': preset, 'randomSeed': 42, 'numThreads': 1}, None)
                self.assertGreater(result.GetNumConformers(), 0)
        with self.assertRaises(RuntimeError):
            conformers.cpp_sampler.embed_multiple_confs(
                Chem.AddHs(Chem.MolFromSmiles('CCO')), 1, {'preset': 'sretkdgv3', 'randomSed': 1}, None)


class TestEmbedOnly(unittest.TestCase):
    """--embed-only writes each ring conformation's initial embedding, unsampled."""

    SULFONAMIDE = 'O=S(=O)(Nc1ccccc1)c1ccccc1'

    def test_flag_is_parsed_and_reaches_the_run_config(self):
        for argv in (['-3d', '--embed-only'], ['-3d', '-eo']):
            with self.subTest(argv=argv):
                args = parsers.parseArguments(argv)
                self.assertTrue(args.embed_only)
                self.assertTrue(conformers.ConformerRunConfig.from_args(args).embed_only)
        args = parsers.parseArguments(['-3d'])
        self.assertFalse(args.embed_only)
        self.assertFalse(conformers.ConformerRunConfig.from_args(args).embed_only)

    def test_batch_jobs_forward_the_option_string(self):
        args, parser = parsers.parseArguments(['-3d', '-eo'], batch_mode=True)
        flags = parse_flags_single_job(args, parser).split()
        self.assertIn('--embed-only', flags)
        self.assertNotIn('--embed_only', flags)

    @unittest.skipUnless(CPP_AVAILABLE, 'requires the C++ sampling extension')
    def test_initial_embedding_is_kept_without_sampling(self):
        generator = ConformerGenerator(self.SULFONAMIDE, name='phenylbenzenesulfonamide')
        self.assertEqual(len(generator.ring_confs), 2)
        embedded = [mol.GetConformer(0).GetPositions().tolist() for mol in generator.ring_confs]
        with patch.object(ConformerGenerator, 'conf_sampling') as sampling, \
                patch.object(conformers.cpp_sampler, 'stochastic_sampling_discrete') as sampler:
            generator.use_initial_embedding()
            with tempfile.TemporaryDirectory() as temp_dir:
                cwd = os.getcwd()
                os.chdir(temp_dir)
                try:
                    os.makedirs('sdf')
                    generator.to_sdf()
                    written = sorted(os.listdir('sdf'))
                    records = [list(Chem.SDMolSupplier(f'sdf/{name}', removeHs=False))
                               for name in written]
                finally:
                    os.chdir(cwd)
        sampling.assert_not_called()
        sampler.assert_not_called()
        self.assertTrue(generator.conf_sampled)
        self.assertTrue(generator.atom_maps)
        self.assertEqual(written, ['phenylbenzenesulfonamide.nr0.sdf',
                                   'phenylbenzenesulfonamide.nr1.sdf'])
        self.assertEqual([len(mols) for mols in records], [1, 1])
        # The SDF keeps four decimals of the embedded coordinates.
        for mols, positions in zip(records, embedded):
            for written_xyz, embedded_xyz in zip(mols[0].GetConformer().GetPositions().tolist(), positions):
                for written_value, embedded_value in zip(written_xyz, embedded_xyz):
                    self.assertAlmostEqual(written_value, embedded_value, places=3)

    @unittest.skipUnless(CPP_AVAILABLE and conformers.AMSOLCPP_AVAILABLE,
                         'requires the C++ sampling extension and AMSOLcpp')
    def test_run_writes_one_record_per_ring_conformation(self):
        df = DataFrame({'smiles': [self.SULFONAMIDE, 'Oc1ccc(Cl)c(Cl)c1'],
                        'ids': ['sulfonamide', 'dichlorophenol']})
        args = parsers.parseArguments(['-3d', '-eo', '-f', 'sdf', 'mol2', 'db2'])
        with tempfile.TemporaryDirectory() as temp_dir:
            cwd = os.getcwd()
            os.chdir(temp_dir)
            try:
                with patch.object(ConformerGenerator, 'conf_sampling') as sampling:
                    conformers.gen_conf_chunk(df, args)
                sampling.assert_not_called()
                self.assertEqual(sorted(os.listdir('sdf')),
                                 ['dichlorophenol.sdf', 'sulfonamide.nr0.sdf', 'sulfonamide.nr1.sdf'])
                self.assertEqual(sorted(os.listdir('mol2')),
                                 ['dichlorophenol.mol2', 'sulfonamide.nr0.mol2', 'sulfonamide.nr1.mol2'])
                for name in os.listdir('sdf'):
                    with self.subTest(sdf=name):
                        self.assertEqual(len(Chem.SDMolSupplier(f'sdf/{name}')), 1)
                # DB2 keeps one file per molecule, now holding one conformer per ring conformation.
                self.assertEqual(sorted(os.listdir('db2')), ['dichlorophenol.db2', 'sulfonamide.db2'])
                for name in os.listdir('db2'):
                    with self.subTest(db2=name):
                        self.assertGreater(Path(f'db2/{name}').stat().st_size, 0)
            finally:
                os.chdir(cwd)


@unittest.skipUnless(CPP_AVAILABLE, 'requires the C++ sampling extension')
class TestConformerBudgetPerRingConformation(unittest.TestCase):
    """--numconfs is shared over the ring conformations, remainder first.

    N-phenylbenzenesulfonamide matches the sulfonamide scaffold, so there are two
    ring conformations to share the budget.
    """

    SMILES = 'O=S(=O)(Nc1ccccc1)c1ccccc1'

    def generator(self):
        generator = ConformerGenerator(self.SMILES, name='phenylbenzenesulfonamide')
        # 'fixed' is the default mode, so conf_sampling delegates to conf_samplingv2.
        self.assertEqual(generator.mode, 'fixed')
        self.assertEqual(len(generator.ring_confs), 2)
        return generator

    def requested_counts(self, numConfs):
        generator = self.generator()
        requested = []

        def sampler(*args, **kwargs):
            requested.append(kwargs['numConfs'])
            return Chem.Mol(kwargs['mol'])

        with patch.object(conformers.cpp_sampler, 'stochastic_sampling_discrete',
                          side_effect=sampler):
            generator.conf_sampling(numConfs=numConfs)
        return generator, requested

    def test_budget_is_split_with_the_remainder_first(self):
        for numConfs, expected in ((20, [10, 10]), (3, [2, 1]), (2, [1, 1])):
            with self.subTest(numConfs=numConfs):
                generator, requested = self.requested_counts(numConfs)
                self.assertEqual(requested, expected)
                self.assertEqual(len(generator.ring_confs), 2)

    def test_ring_conformation_without_budget_is_skipped(self):
        # int(1 / 2) used to ask the sampler for zero conformers, which it rejects,
        # so the molecule came out of a --numconfs 1 run with no file at all.
        generator, requested = self.requested_counts(1)
        self.assertEqual(requested, [1])
        self.assertEqual(len(generator.ring_confs), 1)

    def test_skipped_ring_conformation_is_not_written(self):
        generator, _ = self.requested_counts(1)
        with tempfile.TemporaryDirectory() as temp_dir:
            cwd = os.getcwd()
            os.chdir(temp_dir)
            try:
                os.makedirs('sdf')
                os.makedirs('mol2')
                generator.to_sdf()
                generator.to_mol2()
            finally:
                os.chdir(cwd)
            # One ring conformation left: written under the plain name, as for any
            # molecule with a single ring conformation.
            self.assertEqual(sorted(os.listdir(f'{temp_dir}/sdf')),
                             ['phenylbenzenesulfonamide.sdf'])
            self.assertEqual(sorted(os.listdir(f'{temp_dir}/mol2')),
                             ['phenylbenzenesulfonamide.mol2'])

    def test_a_sampler_that_raises_reaches_the_fallback(self):
        generator = self.generator()

        def failed(*args, **kwargs):
            mol = Chem.Mol(kwargs['mol'])
            mol.SetProp('Failed_sampling', '1')
            return mol

        with patch.object(conformers.cpp_sampler, 'stochastic_sampling_discrete',
                          side_effect=RuntimeError('Conformer and attempt counts '
                                                   'must be positive')), \
                patch.object(ConformerGenerator, 'stochastic_sampling',
                             side_effect=failed) as fallback:
            generator.conf_sampling(numConfs=2)
        # An extension that raises leaves stochastic_sampling_v2 returning None, which
        # has to read as a failed sampling rather than as an AttributeError.
        self.assertEqual(fallback.call_count, 2)
        self.assertEqual([call.kwargs['numConfs'] for call in fallback.call_args_list], [1, 1])
        self.assertEqual(len(generator.ring_confs), 2)

    def test_fallback_that_returns_none_keeps_the_embedding(self):
        generator = self.generator()
        with patch.object(conformers.cpp_sampler, 'stochastic_sampling_discrete',
                          side_effect=RuntimeError('boom')), \
                patch.object(ConformerGenerator, 'stochastic_sampling', return_value=None):
            generator.conf_sampling(numConfs=2)
        # Both samplers failed: each ring conformation keeps its single embedded conformer.
        self.assertEqual([mol.GetNumConformers() for mol in generator.ring_confs], [1, 1])


class TestRestoreInterruptedDb2Archive(unittest.TestCase):
    """Restarting from a db2.tgz whose writer was killed (time limit, memory)."""

    @staticmethod
    def _write_archive(path, names):
        with tarfile.open(path, 'w:gz') as archive:
            for name in names:
                # Incompressible content, so cutting the file cuts a member.
                data = os.urandom(20000)
                info = tarfile.TarInfo(name=f'{name}.db2')
                info.size = len(data)
                archive.addfile(info, io.BytesIO(data))

    def _restore(self, restart_tgz, output_tgz):
        with tarfile.open(output_tgz, 'w:gz') as archive:
            processed = conformers._restore_db2_archive(archive, str(restart_tgz))
        with tarfile.open(output_tgz, 'r:gz') as archive:
            restored = [member.name.removesuffix('.db2') for member in archive.getmembers()]
        return processed, restored

    def test_complete_archive_is_restored_in_full(self):
        names = [f'mol{i}' for i in range(5)]
        with tempfile.TemporaryDirectory() as temp_dir:
            restart_tgz = Path(temp_dir) / 'restart_in.db2.tgz'
            self._write_archive(restart_tgz, names)
            processed, restored = self._restore(restart_tgz, Path(temp_dir) / 'in.db2.tgz')
            self.assertEqual(processed, set(names))
            self.assertEqual(restored, names)
            self.assertFalse(restart_tgz.exists())

    def test_truncated_archive_keeps_the_complete_members(self):
        names = [f'mol{i}' for i in range(20)]
        with tempfile.TemporaryDirectory() as temp_dir:
            restart_tgz = Path(temp_dir) / 'restart_in.db2.tgz'
            self._write_archive(restart_tgz, names)
            content = restart_tgz.read_bytes()
            # A killed writer leaves no gzip trailer and stops inside a member.
            restart_tgz.write_bytes(content[:len(content) // 2])
            with self.assertLogs('msani', level='WARNING'):
                processed, restored = self._restore(restart_tgz, Path(temp_dir) / 'in.db2.tgz')
            # The members before the cut are kept, in order, and nothing else.
            self.assertTrue(0 < len(restored) < len(names))
            self.assertEqual(restored, names[:len(restored)])
            self.assertEqual(processed, set(restored))
            self.assertFalse(restart_tgz.exists())

    def test_unreadable_archive_starts_fresh(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            restart_tgz = Path(temp_dir) / 'restart_in.db2.tgz'
            restart_tgz.write_bytes(b'not a gzip file')
            with self.assertLogs('msani', level='WARNING'):
                processed, restored = self._restore(restart_tgz, Path(temp_dir) / 'in.db2.tgz')
            self.assertEqual(processed, set())
            self.assertEqual(restored, [])
            self.assertFalse(restart_tgz.exists())


if __name__ == '__main__':
        unittest.main()
