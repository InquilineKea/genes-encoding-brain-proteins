from evolution_extract import code,GOOD,changes,synsites,align,calc,jc
assert len(code)==64 and len(GOOD)==61
assert code['ATG']=='M' and code['TAA']=='*' and code['TGG']=='W'
assert changes('AAA','AAG')==(1.,0.)
assert changes('AAA','AAC')==(0.,1.)
assert changes('GCT','GCC')==(1.,0.)
assert synsites('ATG')==0 and synsites('GCT')==1.
assert changes('AAA','GAG')==(1.,1.) # two comparable shortest paths
q=align('GCT'*100,'GCT'*100,True)
assert q['dN']==0 and q['dS']==0 and q['omega'] is None and q['alignedCodons']==100
q=align('GCT'*100,'GCC'*4+'GTT'*2+'GCT'*94,True)
assert q['synChanges']==4 and q['nonSynChanges']==2 and q['omega'] is not None
assert q['dN']>0 and q['dS']>q['dN'] and q['windows'][0]['start']==1 and q['windows'][0]['end']==100
q=align('GCT'*100,'---'*30+'GCT'*70,True);assert q['omega'] is None and q['humanCoverage']==.7
q=align('GCT'*100,'G-T'+'GCT'*99,True);assert q['partialGapCodons']==1 and q['omega'] is None
assert align('AAAA','AAAA')['omega'] is None
print('Evolution codon math, opportunity counts, shortest paths and conservative missingness tests passed.')
