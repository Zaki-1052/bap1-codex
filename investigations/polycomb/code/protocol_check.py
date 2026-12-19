# investigations/polycomb/code/protocol_check.py
"""Review command-level differences between the serial instructions and recorded work.

Use the historical tree and final plan. Repetition of a checkpoint, source
code changes and the analytical consequences of each result require separate
checks. This mapping only resolves the recorded command and wrapper history.
"""
from collections import Counter
import argparse
import json
import re

from ledger import LEDGER,LOG,ROOT,WORK,digest,read_rows,save

COMMANDS=read_rows(LEDGER/'executions.tsv')
OBSERVED={q['label']:q for q in COMMANDS}
assert len(OBSERVED)==len(COMMANDS)


def checked(label):
    r=OBSERVED[label]
    assert r['state']=='completed' and r['exit']=='0',r
    assert (ROOT/r['relative_path']).read_text(errors='replace').splitlines()[-1].startswith('exit 0 at ')
    return r


def one_command(key):
    hits=[r for r in COMMANDS if r['normalized']==key and r['state']=='completed']
    if not hits:
        raise KeyError(key)
    return checked(hits[-1]['label'])


def wrapper(line):
    # The last argument here is a log prefix with no analytical meaning.
    requested=line.split()
    labels={'adult_stages.sh':'adult_driver','pif_validate.sh':'pif_reserved','validate.sh':'pooled'}
    script=requested[1].split('/')[-1]
    if script=='validate.sh' and requested[2]=='holdout':
        assert OBSERVED['reserved']['state']=='failed' and OBSERVED['holdout_reserved_branches']['state']=='failed'
        steps=['joint','split','scales','genes','count_check','historic_units','external','branches',
               'forecast','ridge','tree','contacts','contacttest']
        entries=[checked('holdout_branches_supported' if k=='branches' else 'holdout_reserved_'+k) for k in steps]
        assert all(' holdout' in q['normalized'] for q in entries)
        support=read_rows(ROOT/'results/branch_holdout_support.tsv')
        unknown=[(q['grouping'],q['mode']) for q in support if q['reason']!='NA']
        assert unknown==[('me3_d','context')],unknown
        return 'individual_retry',entries,'The wrapper failed. All 13 steps have completions after the supported-only branches rerun. One context match remained unsupported.'
    if script=='marker_stages.sh':
        label={'me1':'me1_second_driver','ac':'ac_driver','k4':'k4_driver','normal':'normal_marker_stages'}[requested[2]]
    else:
        label=labels[script]
    ref=checked(label)
    same=ref['normalized'].removeprefix('env POLYCOMB_NICE=0 ').split()
    assert same[:-1]==requested[:-1],(ref,line)
    return 'log_prefix',[ref],'Different log prefix or scheduling priority.'


def resolution(line):
    if line.startswith('bash $PC/code/') and any(f'/{k}.sh ' in line for k in ['adult_stages','pif_validate','validate','marker_stages']):
        return wrapper(line)
    if line=='$PY -u $PC/code/public_me3.py --filter SRR37101551':
        first=OBSERVED['raw_adult']
        assert first['state']=='without exit record'
        note=json.loads((ROOT/'results/SRR37101551_aligned.json').read_text())
        assert note['hash']==digest(WORK/'fragments/SRR37101551.parquet')
        text=(LOG/'raw_adult.log').read_text()
        assert note['hash'] in text and 'SRR37101551 alignment exit 0' in text
        return 'completed_sample',[first],'The first accession was complete before the unsplit multi-accession process ended. Other seven profiles used verified steps.'
    if line=='$PY -u $PC/code/shipman_input.py metadata':
        return 'earlier_cli',[checked('shipman_ena')],'Metadata was the only action in this earlier version.'
    if line=='env CONWAY_REFERENCE=hard $PY -u $PC/code/conway_reads.py sample':
        selected=checked('conway_selected_check')
        original=(LOG/'conway_selected_check.log').read_text()
        assert 'SRR13204623 selected hashes' in original
        return 'combined_stage',[selected],'Pilot preparation was executed inside the ENA cross-check. Serial instructions recreate that same selection before both uses.'
    if line.endswith('conway_align.py --threads 2 --portion 350000') and 'REFERENCE=hard' in line:
        refs=[checked(k) for k in ['esc_step_1','esc_step_5','conway_parallel_check']]
        return 'staged_workers',refs,'The two pilot profiles used smaller or larger thread and block sizes. The parser layout test uses the same reads.'
    if line.endswith('conway_align.py --threads 4 --portion 350000') and 'REFERENCE=full' in line:
        refs=[checked(k) for k in ['esc_full_step_1','esc_full_step_12','esc_full_step_116','esc_capacity_check']]
        return 'staged_workers',refs,'The full-reference execution used variable threads and overlapping preparation. The serial plan fixes the number of alignment threads.'
    prefix='env CONWAY_REFERENCE=hard '
    if 'taskset -c ' in line and 'conway_parallel_' in line:
        label='conway_parallel_check' if 'REFERENCE=hard' in line else 'conway_parallel_unmasked'
        reference=checked(label)
        def no_core(s):
            return re.sub(r'taskset -c [0-9]+ ', '',s.removeprefix(prefix))
        assert no_core(reference['normalized'])==no_core(line),(line,reference)
        return 'pinned_core',[reference],'The pilot was pinned to a different single CPU. The hard pilot used the original default reference.'
    if line.startswith(prefix):
        ref=one_command(line.removeprefix(prefix))
        return 'hard_default',[ref],'The two-profile pilot used the original default reference. The serial plan names it explicitly.'
    raise KeyError(line)


def run(partial):
    source=read_rows(LEDGER/'rebuild_audit.tsv')
    plan=[q for q in source if q['proposal']=='rebuild_plan_final.txt']
    assert plan and len({q['step'] for q in plan})==len(plan)
    result=[]
    for item in plan:
        line=item['normalized']
        if int(item['successful'])>0:
            status,refs,note='direct',[checked(item['example'])],''
        else:
            try:
                status,refs,note=resolution(line)
            except KeyError:
                if not partial:
                    raise
                status,refs,note='pending',[],'Still requires a completed command or a specific review.'
        result.append(dict(step=item['step'],normalized=line,status=status,
                  exact_successes=item['successful'],examples='|'.join(q['relative_path'] for q in refs),note=note))
    print('Protocol rows',len(result),Counter(q['status'] for q in result))
    for q in result:
        if q['status']!='direct':
            print(q['step'],q['status'],q['examples'])
    if not partial:
        assert not any(q['status']=='pending' for q in result)
        save(result,'final_commands.tsv')


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--progress',action='store_true')
    run(a.parse_args().progress)

