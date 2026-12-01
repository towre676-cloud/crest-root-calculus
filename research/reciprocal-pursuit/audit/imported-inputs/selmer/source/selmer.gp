\\ 2-Selmer group of J for y^2=f, f monic odd degree 5, via x-theta map
\\ local square class of a in L_pr*/squares as F2 vector
sqclass(nf,pr,a)={my(v=nfeltval(nf,a,pr),p=pr.p,e=pr.e,pi,u,m,G,lg,cyc,res=List());
  pi=if(nfeltval(nf,pr.gen[2],pr)==1,pr.gen[2],p);
  u=nfeltdiv(nf,a,nfeltpow(nf,pi,v));
  m=idealpow(nf,pr,if(p==2,2*e+1,1)); G=idealstar(nf,m,2); cyc=G.cyc;
  lg=ideallog(nf,u,G); listput(res,v%2);
  for(j=1,#cyc,if(cyc[j]%2==0,listput(res,lg[j]%2)));
  Vec(res)}
locvec(nf,p,a)={my(P=idealprimedec(nf,p),w=[]);for(i=1,#P,w=concat(w,sqclass(nf,P[i],a)));w}
realvec(nf,a)={my(r1=nf.sign[1],s=nfeltsign(nf,a));vector(r1,i,(1-s[i])/2)}
\\ local image at p sampled from points of Sym^2 C(Q_p): x0-theta and U(theta)
issqQp(q,p)={if(q==0,return(0));my(v=valuation(q,p),u=q/p^v);if(v%2,return(0));
  if(p==2,u%8==1,kronecker(u,p)==1)}
locimage(nf,f,p,target,B)={my(th=Mod(x,nf.pol),L=List(),r=0,tries=0,cand,nU,PU,ok,fx,M);
  while(r<target && tries<B, tries++;
    if(tries%2,
      my(x0=(random(2*p^4)-p^4)/p^random(3)); 
      fx=subst(f,x,x0); if(fx==0||!issqQp(fx,p),next); cand=lift(x0-th),
      my(U=x^2+(random(2*p^3)-p^3)*x+(random(2*p^5)-p^5));
      if(!issquarefree(U),next);
      if(polisirreducible(U),nU=nfinit(U);PU=idealprimedec(nU,p);ok=1;
         fx=lift(Mod(f,U)); for(k=1,#PU, if(!nfislocalpower(nU,PU[k],fx,2),ok=0;break)); if(!ok,next),
         my(rt=nfroots(,U)); if(#rt<2||!issqQp(subst(f,x,rt[1]),p)||!issqQp(subst(f,x,rt[2]),p),next));
      cand=lift(Mod(subst(U,x,th),nf.pol)));
    my(v=locvec(nf,p,cand)); listput(L,v); M=Mod(matrix(#v,#L,i,j,L[j][i]),2);
    if(matrank(M)>r, r++, listpop(L)));
  [Mod(matrix(#L[1],#L,i,j,L[j][i]),2),tries]}
