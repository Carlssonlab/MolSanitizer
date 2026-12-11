"""Continuing an interrupted msani run (--resume, msani_batch --retry)."""

import contextlib
import io
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from msani import batchmode, cli
from msani.io import parsers, resume

GOLDEN = Path(__file__).resolve().parent / 'goldenData'
CHUNK = 7


class Interrupted(Exception):
    pass


class TestResume(unittest.TestCase):
    def setUp(self):
        self.directory = Path(tempfile.mkdtemp())
        self.addCleanup(lambda: __import__('shutil').rmtree(self.directory))
        cwd = os.getcwd()
        os.chdir(self.directory)
        self.addCleanup(os.chdir, cwd)
        self.input = self.directory / 'in0042.smi'
        # Heavy-atom limit rejects some molecules in most chunks; stereoisomer
        # enumeration of the molecules stripped of stereo gives IDs .1, .2 suffixes.
        lines = (GOLDEN / 'in_data100.txt').read_text().splitlines()
        lines = [line.replace('@', '') if index % 5 == 0 else line
                 for index, line in enumerate(lines)]
        self.input.write_text('\n'.join(lines) + '\n')
        patcher = patch.object(cli, 'READ_CHUNK_SIZE', CHUNK)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.reference = self.run_msani('reference')

    def arguments(self, prefix, progress=None):
        args = parsers.parseArguments([])
        args.input_files = [str(self.input)]
        args.prefix = str(self.directory / prefix)
        args.stereoisomers = True
        args.max_isomers = 4
        args.ha = '<=24'
        args.test = True
        args.resume = str(progress) if progress else None
        return args

    def outputs(self, prefix):
        return {kind: (self.directory / f'{prefix}_{kind}.txt').read_bytes()
                for kind in ('clean', 'rejected')}

    def run_msani(self, prefix, progress=None, fail_at=None):
        """Run msani; with fail_at, stop in the middle of that chunk.

        The interrupted chunk has already written its rejected molecules and
        part of a clean line, the way a job killed during a write leaves it.
        """
        args = self.arguments(prefix, progress)
        real = cli.apply_processes
        calls = []

        def apply_processes(chunk, processor, rejected_file, metal_error_file=None):
            calls.append(chunk['ids'].iloc[0])
            result = real(chunk, processor, rejected_file, metal_error_file)
            if len(calls) == fail_at:
                with open(f'{args.prefix}_clean.txt', 'a') as stream:
                    stream.write('CC(C)[C@@H]1CN(CCC')
                raise Interrupted
            return result

        with (patch.object(cli, 'apply_processes', side_effect=apply_processes),
              contextlib.redirect_stdout(io.StringIO())):
            try:
                cli.clean_data(args)
            except Interrupted:
                pass
        self.calls = calls
        return self.outputs(prefix) if fail_at is None else None

    def test_reference_has_rejections_and_suffixes(self):
        self.assertIn(b'ha', self.reference['rejected'])
        self.assertRegex(self.reference['clean'].decode(), r' \S+\.1\r?\n')

    def test_progress_record(self):
        lock = self.directory / 'in0042.lock'
        lock.write_text('')
        self.run_msani('run', lock, fail_at=5)
        progress = resume.read_progress(lock)
        self.assertEqual(progress['chunks'], 4)
        self.assertEqual(progress['chunk_size'], CHUNK)

        self.assertEqual(self.run_msani('run', lock), self.reference)
        # Only the interrupted chunk and the ones after it were processed again.
        self.assertEqual(len(self.calls), 15 - 4)
        self.assertEqual(resume.read_progress(lock)['chunks'], 15)

    def test_interrupted_twice(self):
        lock = self.directory / 'in0042.lock'
        self.run_msani('run', lock, fail_at=3)
        self.run_msani('run', lock, fail_at=6)
        self.assertEqual(resume.read_progress(lock)['chunks'], 2 + 5)
        self.assertEqual(self.run_msani('run', lock), self.reference)

    def test_empty_lock_is_worked_out_from_the_outputs(self):
        for fail_at in (2, 9, 15):
            with self.subTest(fail_at=fail_at):
                lock = self.directory / f'in{fail_at}.lock'
                self.run_msani(f'run{fail_at}', fail_at=fail_at)
                lock.write_text('')
                with self.assertLogs('msani', 'INFO') as logs:
                    self.assertEqual(self.run_msani(f'run{fail_at}', lock), self.reference)
                # The chunk of the last clean molecule is redone, never one before it.
                # Interrupted in the second chunk, that is the first one.
                self.assertLessEqual(len(self.calls), 15 - fail_at + 2)
                if fail_at > 2:
                    self.assertIn('found from the molecules already written',
                                  '\n'.join(logs.output))

    def test_repeated_ids_start_again(self):
        # The same ID before and after the restart point cannot be placed.
        lines = self.input.read_text().splitlines()
        lines[90] = lines[90].split()[0] + ' ' + lines[3].split()[1]
        self.input.write_text('\n'.join(lines) + '\n')
        reference = self.run_msani('reference2')
        lock = self.directory / 'in0042.lock'
        self.run_msani('run', fail_at=12)
        lock.write_text('')
        with self.assertLogs('msani', 'WARNING') as logs:
            self.assertEqual(self.run_msani('run', lock), reference)
        self.assertIn('both before and after', '\n'.join(logs.output))
        self.assertEqual(len(self.calls), 15)

    def test_changed_input_starts_again(self):
        lock = self.directory / 'in0042.lock'
        self.run_msani('run', lock, fail_at=5)
        self.input.write_text(self.input.read_text() + 'CCO extra\n')
        with self.assertLogs('msani', 'WARNING'):
            self.run_msani('run', lock)
        self.assertEqual(len(self.calls), 15)

    def test_windows_line_endings(self):
        self.assertEqual(resume._line_id(b'CCO ZINC1.2\r'), 'ZINC1.2')
        self.assertEqual(resume._line_id(b'CCO "ZINC 1" ha25\r'), 'ZINC 1')

    def test_needs_one_input_file(self):
        args = self.arguments('run', self.directory / 'x.lock')
        args.input_files = [str(self.input), str(self.input)]
        with self.assertRaises(SystemExit), self.assertLogs('msani', 'ERROR'):
            cli.clean_data(args)


class TestRetryAddsResume(unittest.TestCase):
    OLD_CALL = '/opt/msani/bin/msani -i "$smiles_file" -j 1 --stereoisomers >> "$log_file" 2>&1\n'

    def setUp(self):
        self.directory = Path(tempfile.mkdtemp())
        self.addCleanup(lambda: __import__('shutil').rmtree(self.directory))
        self.script = self.directory / 'submit_msani.sh'
        self.script.write_text('#!/bin/bash\n' + self.OLD_CALL)
        self.script.chmod(0o750)

    def add(self, supported, dry_run=False):
        with (patch.object(batchmode, 'msani_supports_resume',
                           return_value=supported) as check,
              contextlib.redirect_stdout(io.StringIO()) as output):
            result = batchmode.add_resume_to_script(self.script, dry_run)
        return result, output.getvalue(), check

    def test_templates_pass_the_lock_file(self):
        for template in (batchmode.slurm_script, batchmode.slurm_script_whole_node):
            self.assertIn('-j 1 --resume "${log_prefix}.lock"', template)

    def test_older_script_is_updated(self):
        result, output, check = self.add(True)
        self.assertTrue(result)
        check.assert_called_once_with('/opt/msani/bin/msani')
        self.assertIn(
            '-i "$smiles_file" -j 1 --resume "${log_prefix}.lock" --stereoisomers',
            self.script.read_text())
        if os.name != 'nt':  # Windows keeps no Unix permission bits
            self.assertEqual(self.script.stat().st_mode & 0o777, 0o750)
        self.assertIn('Updated submit_msani.sh', output)
        # A second retry leaves it as it is.
        result, _, check = self.add(True)
        self.assertTrue(result)
        check.assert_not_called()
        self.assertEqual(self.script.read_text().count('--resume'), 1)

    def test_old_msani_installation_is_left_alone(self):
        result, output, _ = self.add(False)
        self.assertFalse(result)
        self.assertNotIn('--resume', self.script.read_text())
        self.assertIn('start from their first molecule', output)

    def test_dry_run_changes_nothing(self):
        result, output, _ = self.add(True, dry_run=True)
        self.assertTrue(result)
        self.assertNotIn('--resume', self.script.read_text())
        self.assertIn('would be updated', output)

    def test_batch_flags_never_pass_resume_through(self):
        args, parser = parsers.parseArguments(['-i', str(GOLDEN / 'in_data100.txt'), '--resume', 'p'], batch_mode=True)
        self.assertNotIn('--resume', batchmode.parse_flags_single_job(args, parser))


if __name__ == '__main__':
    unittest.main()
