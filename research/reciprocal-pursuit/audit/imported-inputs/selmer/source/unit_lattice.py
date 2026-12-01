"""Verify support and mod-square independence of a proposed S-unit basis."""
def install_checkunits(p,support):
    p('''checkunits(B,v,ps)={
my(n=#v,mat=Mod(matrix(0,n),2),q=29,W,r);
if(n!= B.sign[1]+B.sign[2]+#ps,error("unit dimension"));
for(i=1,n,my(ff=idealfactor(B,v[i]));for(j=1,matsize(ff)[1],if(!setsearch([2,3,5,7,11,13,17,19,23,151],ff[j,1].p),error("S-support"))));
for(i=1,#ps,mat=matconcat([mat;Mod(vector(n,k,nfeltval(B,v[k],ps[i])),2)]));
while(matrank(mat)<n && q<4001,W=idealprimedec(B,q);
for(i=1,#W,r=Mod(vector(n,k,!nfislocalpower(B,W[i],v[k],2)),2);mat=matconcat([mat;r]));q=nextprime(q+1));
if(matrank(mat)!=n,error("unit independence"));print("certified S-unit dimension ",n);1}'''.replace('[2,3,5,7,11,13,17,19,23,151]',str(sorted(support))).replace('\n',' '))
