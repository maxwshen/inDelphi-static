// inDelphi single-site prediction. Derived from inDelphi.py (see LICENSE.txt).
// Model parameters are exported from the original scikit-learn 0.18.1 files.
(function (root) {
  'use strict';
  const sum = xs => xs.reduce((a,b) => a+b,0);
  const entropy = xs => { const total=sum(xs); return -sum(xs.filter(x=>x>0).map(x=>{const p=x/total;return p*Math.log(p)})); };
  function nn(layers, inputs) {
    let x=inputs;
    layers.forEach(([weights,bias], layer) => {
      x=bias.map((b,j)=>{
        let z=b; for(let i=0;i<x.length;i++) z+=x[i]*weights[i][j];
        return layer===layers.length-1 ? z : 0.5*(Math.tanh(z)+1);
      });
    });
    return x[0];
  }
  function matches(left,right) {
    const start=Math.max(right.length-left.length,0); let group=[start], groups=[];
    for(let i=0;i<Math.min(left.length,right.length);i++) {
      if(left[i]===right[start+i]) group.push(start+i+1);
      else {groups.push(group);group=[start+i+1];}
    }
    groups.push(group); return groups;
  }
  function predict(sequence, cut, cell, model) {
    const seq=sequence.toUpperCase();
    if (!/^[ACGT]+$/.test(seq)) throw Error('Only A, C, G and T are allowed in the DNA sequence.');
    if (cut<2 || cut>=seq.length) throw Error('Provide at least two bases before and one base after the cut site.');
    if (!model.cells[cell]) throw Error('Choose a supported cell type.');
    const rows=[];
    for(let dl=1;dl<60;dl++) {
      const left=seq.slice(cut-dl,cut), right=seq.slice(cut,cut+dl);
      if(left.length!==right.length) break;
      for(const mh of matches(left,right)) {
        const ml=mh.length-1; if(!ml) continue;
        const pos=mh[mh.length-1], mhseq=seq.slice(cut-dl+pos-ml,cut-dl+pos);
        const gc=(mhseq.match(/[GC]/g)||[]).length/ml;
        let score=Math.exp(nn(model.nn,[ml,gc])-0.25*dl);
        if(dl===ml) score+=Math.exp(nn(model.nn2,[dl])-0.25*dl);
        rows.push({category:'del',length:dl,position:pos,mh:ml,score});
      }
    }
    for(let dl=1;dl<60;dl++) {
      const at=rows.filter(r=>r.length===dl);
      if(at.length===0 || at.length>1 || at[0].mh!==dl) rows.push({category:'del',length:dl,position:'e',mh:0,score:Math.exp(nn(model.nn2,[dl])-0.25*dl)});
    }
    const phi=sum(rows.map(r=>r.score));
    rows.forEach(r=>r.frequency=r.score/phi);
    let byLength=Array.from({length:28},(_,i)=>sum(rows.filter(r=>r.length===i+1).map(r=>r.frequency)));
    const precision=1-entropy(byLength)/Math.log(28);
    const onehot=b=>Array.from('ACGT',v=>v===b?1:0);
    const cellModel=model.cells[cell];
    const features=[...onehot(seq[cut-1]),...onehot(seq[cut]),precision,Math.log(phi)].map((v,i)=>(v-cellModel.normalizer[i][0])/cellModel.normalizer[i][1]);
    const distances=cellModel.x.map((x,i)=>({i,d:Math.sqrt(sum(x.map((v,j)=>(v-features[j])**2)))})).sort((a,b)=>a.d-b.d).slice(0,5);
    const zero=distances.some(x=>x.d===0);
    const weights=distances.map(x=>zero ? (x.d===0?1:0) : 1/x.d);
    const rate=sum(distances.map((n,i)=>weights[i]*(Array.isArray(cellModel.y[n.i])?cellModel.y[n.i][0]:cellModel.y[n.i])))/sum(weights);
    let base=cellModel.bp;
    if(cell==='mESC'||cell==='U2OS') base=base[seq[cut-2]][seq[cut-1]][seq[cut]];
    else base=base[seq[cut-1]];
    Object.entries(base).forEach(([inserted,frequency])=>rows.push({category:'ins',length:1,position:null,mh:null,inserted,frequency:frequency*rate/(1-rate)}));
    const total=sum(rows.map(r=>r.frequency));
    rows.forEach(r=>{r.frequency=r.frequency/total*100;delete r.score});
    const fs=[0,0,0];
    rows.forEach(r=>fs[r.category==='ins'?1:(3-r.length%3)%3]+=r.frequency);
    const dels=rows.filter(r=>r.category==='del'), ins=rows.filter(r=>r.category==='ins');
    const stats={Phi:phi,Precision:1-entropy(rows.map(r=>r.frequency))/Math.log(rows.length),
      '1-bp ins frequency':sum(ins.map(r=>r.frequency)), 'MH del frequency':sum(dels.filter(r=>r.position!=='e').map(r=>r.frequency)),
      'MHless del frequency':sum(dels.filter(r=>r.position==='e').map(r=>r.frequency)),
      'Frameshift frequency':fs[1]+fs[2], 'Frame +0 frequency':fs[0], 'Frame +1 frequency':fs[1], 'Frame +2 frequency':fs[2],
      'Highest outcome frequency':Math.max(...rows.map(r=>r.frequency)), 'Highest del frequency':Math.max(...dels.map(r=>r.frequency)),
      'Highest ins frequency':Math.max(...ins.map(r=>r.frequency)), 'Expected indel length':sum(rows.map(r=>r.frequency*r.length/100)),
      'Reference sequence':seq,Cutsite:cut,Celltype:cell};
    return {rows,stats};
  }
  function expand(rows,seq,cut,max=60){const out=[];for(const r of rows){if(r.position!=='e'){out.push({...r});continue}if(r.length>=max)continue;const dl=r.length, a=seq.slice(cut-dl,cut), b=seq.slice(cut,cut+dl), groups=matches(a,b), singleton=i=>groups.some(g=>g.length===1&&g[0]===i);const ends=[0,dl].filter(singleton), middle=Array.from({length:dl-1},(_,i)=>i+1).filter(singleton), n=ends.length+(middle.length?1:0);if(!n)continue;ends.forEach(position=>out.push({...r,position,frequency:r.frequency/n}));middle.forEach(position=>out.push({...r,position,frequency:r.frequency/n/middle.length}));}return out}
  root.inDelphi={predict,matches,expand};
})(typeof globalThis==='undefined' ? this : globalThis);
