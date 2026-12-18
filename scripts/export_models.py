"""Export the original inDelphi parameters and parity fixtures.

Run in the original app's Python 3.6 / scikit-learn 0.18.1 environment:
    python scripts/export_models.py ../inDelphi-app
The input pickle files must be trusted; never run this on untrusted models.
"""
import json, os, pickle, random, sys
import pandas as pd
import numpy as np

root = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else '../inDelphi-app')
sys.path.insert(0, root)
import inDelphi

def load(name):
    with open(os.path.join(root, 'model', name + '.pkl'), 'rb') as f:
        return pickle.load(f, encoding='latin1')
def convert(x):
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, np.generic): return x.item()
    if isinstance(x, dict): return {str(k): convert(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [convert(v) for v in x]
    return x

out = {'nn': convert(load('aax_aag_nn')), 'nn2': convert(load('aax_aag_nn2')), 'cells': {}}
for cell in ['mESC','U2OS','HEK293','HCT116','K562']:
    model = load('rate_model_' + cell)
    assert model.n_neighbors == 5 and model.weights == 'distance' and model.p == 2
    out['cells'][cell] = {'normalizer':convert(load('Normalizer_'+cell)), 'bp':convert(load('bp_model_'+cell)), 'x':convert(model._fit_X), 'y':convert(model._y)}
with open('public/model.json','w') as f: json.dump(out, f, separators=(',',':'), allow_nan=False)
refs = {}
for cell in out['cells']:
    refs[cell] = {}
    for metric in ['Precision', 'Phi', 'Frameshift frequency']:
        with open(os.path.join(root, 'statistics', cell + '_' + metric + '.pkl'),'rb') as f:
            bins, counts, step = pickle.load(f, encoding='latin1')
        refs[cell][metric] = {'x':convert(bins), 'counts':convert(counts), 'step':convert(step)}
with open('public/reference.json','w') as f: json.dump(refs, f, separators=(',',':'),allow_nan=False)

inDelphi.init_model()
sequences = [
 ('AGAATCGCCCGCGGTCCATCCTTTATCAGCGGGAATTCAAGCGCACCAGCCAGAGGTGTA','CCGTGGACGTGAGAAAGAAGAAACATAATATTCGCACTAGATCCATCCCCATACCTGACC'),
 ('ACGT'*15,'TGCA'*15),
 ('GATTACAGCT'*6,'TGCATCAGGT'*6),
 ('ACGTACGTAC','TGCATGCATG'),
 ('AC','GT'),
 ('A'*30,'T'*30),
]
rng = random.Random(20261218)
for _ in range(12):
    sequences.append((''.join(rng.choice('ACGT') for _ in range(60)), ''.join(rng.choice('ACGT') for _ in range(60))))
cases=[]
for left,right in sequences:
    for cell in out['cells']:
        df, stats = inDelphi.predict(left+right,len(left),cell)
        expanded = inDelphi.add_mhless_genotypes(df, pd.DataFrame([stats]), length_cutoff=6)
        case = {'left':left,'right':right,'cell':cell,'rows':json.loads(df.to_json(orient='records',double_precision=15)), 'stats':convert(stats), 'expanded':json.loads(expanded.to_json(orient='records',double_precision=15))}
        if len(cases) < 5:
            full = inDelphi.add_mhless_genotypes(df, pd.DataFrame([stats]))
            case['expanded_full'] = json.loads(full.to_json(orient='records', double_precision=15))
        cases.append(case)
with open('tests/fixtures.json','w') as f: json.dump(cases,f,separators=(',',':'),allow_nan=False)
print('Exported model parameters, reference distributions, and %d parity cases.' % len(cases))
