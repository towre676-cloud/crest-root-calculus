from reflection import f_ref
from sieve_norm import Sieve
import json
L=Sieve(next(j for j in json.load(open('basis_results.json'))['norm_height_bases'] if j['key']==[3,2,1]));p=L.p;M=p**5
r=json.load(open('reflection_contents_3_2_1.json'));rhs=tuple(r['rhs'][0]);assert len(r['rhs'])==1
pts=[]
for ch,t in r['survivors']:
    assert ch==0 and f_ref(L,t,ch)==rhs
    v=f_ref(L,t+p*p,ch);delta=tuple((a-b)//(p*p)%p for a,b in zip(v,rhs));assert all((a-b)%(p*p)==0 for a,b in zip(v,rhs));assert delta[0]
    pts.append(dict(t_mod_p5=t,t_mod_p2=t%(p*p),derivative_mod_p=delta,known=t in (pow(2,-1,M),(-pow(2,-1,M))%M)))
assert len(pts)==4 and len({j['t_mod_p2'] for j in pts})==4 and sum(j['known'] for j in pts)==2
print(json.dumps(pts,indent=2));json.dump(pts,open('final_isolation_3_2_1.json','w'),indent=2)
