# investigations/polycomb/code/conway_parallel_check.py
"""Check the active three- and four-thread Bowtie layouts against the one-thread SAM."""
import hashlib
import os

from conway_verify import BASE_DIR, DT, REFS, TAB, align, fragment_file, hash_file, np, pd, reference, write


def run():
    pilot = BASE_DIR / 'pilot'
    inputs = [pilot / f'mate{mate}.fq' for mate in (1, 2)]
    hashes = [hash_file(p) for p in inputs]
    original = pd.read_csv(TAB / 'conway_parse_check.tsv', sep='\t').set_index('species')
    print('CPU affinity', sorted(os.sched_getaffinity(0)))
    print('pilot mate hashes', hashes)
    result = []
    for species in REFS:
        truth = np.sort(reference(pilot / f'{species}.sam', species), order='spot')
        for n_threads in (3, 4):
            output = BASE_DIR / f'parallel{n_threads}'
            output.mkdir(exist_ok=True)
            # Nonaligned cuts help detect an offset error in the multithreaded reader.
            parts = []
            for offset, size in ((0, 1973), (1973, 3027)):
                record = align(inputs, output, species, offset, size, n_threads)
                data = np.fromfile(fragment_file(output, species, offset), DT)
                assert len(data) == record['mapped'] + record['suppressed']
                parts.append(data)
            checked = np.sort(np.concatenate(parts), order='spot')
            np.testing.assert_array_equal(checked, truth)
            digest = hashlib.sha256(checked.tobytes()).hexdigest()
            assert digest == original.at[species, 'sha']
            result.append(dict(species=species, threads=n_threads, pairs=5000,
                               n_reported=len(checked), n_unique=(checked['ch'] > 0).sum(),
                               n_suppressed=(checked['ch'] == 0).sum(), sha=digest,
                               mate_1_sha=hashes[0], mate_2_sha=hashes[1]))
    frame = pd.DataFrame(result)
    print(frame.to_string(index=False))
    write(frame, TAB / 'conway_parallel_check.tsv')


if __name__ == '__main__':
    run()
