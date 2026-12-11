"""Continue an interrupted msani run instead of starting it again.

msani reads its input in chunks of a fixed number of records and appends the
results of each chunk to the clean, rejected and metal-error files. After every
chunk the number of chunks done and the size of each output file are written to
a progress file. msani_batch uses the job's lock file for this, so the lock both
marks an unfinished job and tells how far it got.

On a resumed run the output files are cut back to the recorded sizes, which
removes whatever the interrupted chunk had written, and the chunks already done
are skipped.

A lock left by a version without progress records is empty. The restart point is
then worked out from the outputs themselves: the last molecule in the clean file
is looked up in the input (without the .1 or _1 suffixes of enumerated
molecules), its chunk is processed again, and every output line
from that chunk on is removed. Any doubt about that mapping (unknown or repeated
IDs) starts the job from the beginning instead.
"""

import csv
import logging
import os
import re

import numpy as np
from pandas.util import hash_array

logger = logging.getLogger('msani')

PROGRESS_HEADER = 'msani-progress 1'
_SUFFIX = re.compile(r'^(.*)[._]\d+$')


class ResumeError(Exception):
    """The previous run cannot be continued safely."""


def write_progress(path, chunks_done, chunk_size, input_size, outputs):
    """Record that ``chunks_done`` chunks are complete, atomically."""
    lines = [PROGRESS_HEADER,
             f'chunk_size {chunk_size}',
             f'input_size {input_size}',
             f'chunks {chunks_done}']
    for output in outputs:
        size = os.path.getsize(output) if os.path.exists(output) else 0
        lines.append(f'output {size} {output}')
    temporary = f'{path}.tmp'
    with open(temporary, 'w', encoding='utf-8') as handle:
        handle.write('\n'.join(lines) + '\n')
    # Replacing the file keeps it in place at every moment, so msani_batch
    # never sees a finished job while this run is still going.
    os.replace(temporary, path)


def read_progress(path):
    """Return the recorded progress, or None for a missing or empty file."""
    try:
        with open(path, encoding='utf-8') as handle:
            text = handle.read()
    except FileNotFoundError:
        return None
    if not text.strip():
        return None
    lines = text.splitlines()
    if lines[0] != PROGRESS_HEADER:
        raise ResumeError(f'{path} is not an msani progress record')
    progress = {'outputs': {}}
    try:
        for line in lines[1:]:
            key, value = line.split(' ', 1)
            if key == 'output':
                size, output = value.split(' ', 1)
                progress['outputs'][output] = int(size)
            else:
                progress[key] = int(value)
        for key in ('chunk_size', 'input_size', 'chunks'):
            progress[key]
    except (KeyError, ValueError) as error:
        raise ResumeError(f'{path} is incomplete or damaged') from error
    return progress


def prepare(progress_path, input_file, outputs, chunk_size, read_chunks):
    """Set up the outputs of ``input_file`` and return the chunks to skip.

    ``outputs`` are the clean, rejected and metal-error files of this input.
    ``read_chunks`` returns a fresh iterator over the input chunks; it is only
    used when the restart point has to be worked out from the outputs.
    Whenever the run cannot be continued, the outputs are removed and 0 is
    returned, so the input is processed from the beginning.
    """
    outputs = [str(output) for output in outputs]
    input_size = os.path.getsize(input_file)
    try:
        progress = read_progress(progress_path)
        if progress is not None:
            skip = _resume_from_record(progress, outputs, chunk_size, input_size)
            how = 'its progress record'
        elif any(os.path.exists(output) and os.path.getsize(output) for output in outputs):
            skip = _resume_from_outputs(outputs, chunk_size, read_chunks)
            how = 'the molecules already written'
        else:
            skip = 0
    except ResumeError as error:
        logger.warning('Cannot continue the previous run (%s); starting from the beginning.', error)
        print(f'Cannot continue the previous run ({error}); starting from the beginning.')
        skip = 0
    if skip:
        message = (f'Continuing the previous run: skipping the first {skip * chunk_size:,} '
                   f'input records ({skip} chunks), found from {how}.')
        logger.info(message)
        print(message)
    else:
        for output in outputs:
            if os.path.exists(output):
                os.remove(output)
    write_progress(progress_path, skip, chunk_size, input_size, outputs)
    return skip


def _resume_from_record(progress, outputs, chunk_size, input_size):
    if progress['chunk_size'] != chunk_size:
        raise ResumeError(f"it read the input in chunks of {progress['chunk_size']} "
                          f'records, this version reads {chunk_size}')
    if progress['input_size'] != input_size:
        raise ResumeError('the input file has changed')
    if set(progress['outputs']) != set(outputs):
        raise ResumeError('it wrote to other output files')
    for output, size in progress['outputs'].items():
        actual = os.path.getsize(output) if os.path.exists(output) else 0
        if actual < size:
            raise ResumeError(f'{output} is shorter than recorded')
    for output, size in progress['outputs'].items():
        if os.path.exists(output):
            os.truncate(output, size)
    return progress['chunks']


def _hash(text):
    return hash_array(np.array([text], dtype=object))[0]


def _contains(sorted_hashes, value):
    position = np.searchsorted(sorted_hashes, value)
    return position < len(sorted_hashes) and sorted_hashes[position] == value


def _candidates(identifier):
    """The ID as written and without the .1, _1, _01 ... suffixes msani adds."""
    yield identifier
    while (match := _SUFFIX.match(identifier)):
        identifier = match.group(1)
        yield identifier


def _line_id(line):
    # Output written on Windows ends its lines with \r\n.
    text = line.rstrip(b'\r').decode('utf-8', errors='replace')
    fields = next(csv.reader([text],
                             delimiter=' ', quotechar='"'), [])
    if len(fields) < 2 or not fields[1]:
        raise ResumeError(f'cannot read the ID of output line {line[:80]!r}')
    return fields[1]


def _lines_backwards(path, block_size=1 << 20):
    """Yield (offset, line) for the complete lines of a file, last line first.

    Bytes after the last newline were cut off by the interruption and are
    left out.
    """
    with open(path, 'rb') as handle:
        position = handle.seek(0, os.SEEK_END)
        buffer = b''          # bytes from position on, not yet yielded
        found_end = False
        while position > 0:
            start = max(0, position - block_size)
            handle.seek(start)
            buffer = handle.read(position - start) + buffer
            position = start
            if not found_end:
                newline = buffer.rfind(b'\n')
                if newline < 0:
                    continue
                buffer = buffer[:newline + 1]
                found_end = True
            # Up to the first newline the buffer may hold the end of a line
            # that starts in an earlier block; keep that part for later.
            head_end = -1 if position == 0 else buffer.find(b'\n')
            if head_end < 0 and position > 0:
                continue
            offset = position + head_end + 1
            lines = []
            for line in buffer[head_end + 1:].split(b'\n')[:-1]:
                lines.append((offset, line))
                offset += len(line) + 1
            yield from reversed(lines)
            buffer = buffer[:head_end + 1]


def _resume_from_outputs(outputs, chunk_size, read_chunks):
    hashes = []
    for chunk in read_chunks():
        hashes.append(hash_array(chunk['ids'].to_numpy(dtype=object)))
    hashes = np.concatenate(hashes) if hashes else np.empty(0, dtype=np.uint64)

    clean = outputs[0]
    last = next(_lines_backwards(clean), None) if os.path.exists(clean) else None
    if last is None:
        return 0
    rows = set()
    for candidate in _candidates(_line_id(last[1])):
        rows.update(np.flatnonzero(hashes == _hash(candidate)).tolist())
    chunks = {row // chunk_size for row in rows}
    if len(chunks) != 1:
        raise ResumeError('the last molecule written could not be traced to one '
                          'place in the input')
    first_redone = chunks.pop()
    if first_redone == 0:
        return 0

    boundary = first_redone * chunk_size
    done = np.unique(hashes[:boundary])
    redone = np.unique(hashes[boundary:])
    if np.intersect1d(done, redone, assume_unique=True).size:
        raise ResumeError('some IDs occur both before and after the restart point')

    def is_redone(line):
        sides = set()
        for candidate in _candidates(_line_id(line)):
            value = _hash(candidate)
            if _contains(done, value):
                sides.add(False)
            if _contains(redone, value):
                sides.add(True)
        if len(sides) != 1:
            raise ResumeError(f'cannot place output line {line[:80]!r} in the input')
        return sides.pop()

    cuts = {}
    for output in outputs:
        if not os.path.exists(output):
            continue
        cut = 0
        for offset, line in _lines_backwards(output):
            if not is_redone(line):
                cut = offset + len(line) + 1
                break
        cuts[output] = cut
    for output, cut in cuts.items():
        os.truncate(output, cut)
    return first_redone
