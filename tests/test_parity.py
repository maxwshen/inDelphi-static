"""Compare browser JS predictions with the original Python app fixtures.

Requires: pip install quickjs
"""
import json, pathlib, quickjs
root=pathlib.Path(__file__).resolve().parent.parent
ctx=quickjs.Context()
ctx.eval((root/'public/model.js').read_text())
ctx.eval('const model = '+(root/'public/model.json').read_text()+';')
cases=json.loads((root/'tests/fixtures.json').read_text())
worst=0
for case in cases:
    seq=case['left']+case['right']
    actual=json.loads(ctx.eval('JSON.stringify(inDelphi.predict(%s,%d,%s,model))' % (json.dumps(seq),len(case['left']),json.dumps(case['cell']))))
    assert len(actual['rows'])==len(case['rows']), (case['cell'],len(actual['rows']),len(case['rows']))
    for i,(a,b) in enumerate(zip(actual['rows'],case['rows'])):
        assert a['category']==b['Category'] and a['length']==b['Length'] and a['position']==b['Genotype position'] and a.get('inserted')==b.get('Inserted Bases') and a['mh']==b.get('Microhomology length'), (case['cell'],i,a,b)
        delta=abs(a['frequency']-b['Predicted frequency']); worst=max(worst,delta)
        assert delta<1e-8,(case['cell'],i,delta,a,b)
    expanded=json.loads(ctx.eval('JSON.stringify(inDelphi.expand(inDelphi.predict(%s,%d,%s,model).rows,%s,%d,6))' % (json.dumps(seq),len(case['left']),json.dumps(case['cell']),json.dumps(seq),len(case['left']))))
    def key(category, length, pos, inserted):
        return (category,int(length),str(pos),str(inserted))
    got={key(r['category'],r['length'],r['position'],r.get('inserted')):r['frequency'] for r in expanded}
    expected={key(r['Category'],r['Length'],r['Genotype position'],r.get('Inserted Bases')):r['Predicted frequency'] for r in case['expanded']}
    assert got.keys()==expected.keys(), (case['cell'],got.keys()-expected.keys(),expected.keys()-got.keys())
    assert max(abs(got[k]-expected[k]) for k in got)<1e-8
    if 'expanded_full' in case:
        expanded=json.loads(ctx.eval('JSON.stringify(inDelphi.expand(inDelphi.predict(%s,%d,%s,model).rows,%s,%d))' % (json.dumps(seq),len(case['left']),json.dumps(case['cell']),json.dumps(seq),len(case['left']))))
        got={key(r['category'],r['length'],r['position'],r.get('inserted')):r['frequency'] for r in expanded}
        expected={key(r['Category'],r['Length'],r['Genotype position'],r.get('Inserted Bases')):r['Predicted frequency'] for r in case['expanded_full']}
        assert got.keys()==expected.keys(), (case['cell'],got.keys()-expected.keys(),expected.keys()-got.keys())
        assert max(abs(got[k]-expected[k]) for k in got)<1e-8
    for key, expected in case['stats'].items():
        if isinstance(expected,(int,float)) and key!='Cutsite':
            delta=abs(actual['stats'][key]-expected);worst=max(worst,delta)
            assert delta<1e-8,(case['cell'],key,delta)
print('Passed %s cases across all five cell types; maximum absolute difference %.3g' %(len(cases),worst))
