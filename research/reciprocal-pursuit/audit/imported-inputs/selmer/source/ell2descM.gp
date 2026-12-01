\\ 2-descent for E: Y^2 = P(X) (monic cubic over L = Q(y), y^5-y+1), via x - e map into L' = L[X]/P
read("selmer.gp");
issqL(nf,a) = { if(a==0,return(0)); my(Z=varhigher("Zq")); #nfroots(nf, Z^2 - lift(a))>0 };
descB(BP,P) = { my(nf=nfinit(BP), bnfL=bnfinit(BP,1), rnf=rnfinit(nf,P), Lp=rnf.polabs,
   B=bnfinit(Lp,1), nfp=B.nf, S=[2,19,151], SL=[], SP=[], gens, ee);
  for(i=1,#S, SL=concat(SL,idealprimedec(nf,S[i])); SP=concat(SP,idealprimedec(nfp,S[i])));
  my(SPb=SP, SLb=SL, addq=List(), qq=2, su);
  su=bnfsunit(B,SPb);
  while(su[5][1]%2==0, qq=nextprime(qq+1); if(qq==19||qq==151, next);
     listput(addq,qq); SPb=concat(SPb,idealprimedec(nfp,qq)); SLb=concat(SLb,idealprimedec(nf,qq)); su=bnfsunit(B,SPb));
  print("  enlarged S by good primes ",Vec(addq),"; S-class group ",su[5][2]);
  gens=concat(concat([nfbasistoalg(nfp,B.tu[2])],B.fu),su[1]); gens=apply(g->lift(g),gens);
  my(n=#gens); print("  L' signature ",nfp.sign," dim L'(S,2)=",n);
  \\ L(S,2) coordinates of relative norms -> square condition
  my(suL=bnfsunit(bnfL,SLb), Cn=List());
  my(normvec(a)= my(v=bnfissunit(bnfL,suL,lift(rnfeltnorm(rnf,rnfeltabstorel(rnf,a))))); if(#v==0,error("norm not S-unit")); Vec(v%2));
  my(NM=Mod(matrix(#normvec(gens[1]),n,i,k,normvec(gens[k])[i]),2));
  my(C=NM);
  \\ real places of L: one real embedding; count real roots of P there
  \\ local conditions at primes v of L in S
  for(i=1,#SL, my(v=SL[i], p=v.p, W=idealprimedec(nfp,p), Wv=[], tgt, nroots=0);
     \\ primes of L' above v: those w with w cap L = v; detect via relative norm valuation
     my(piv=lift(rnfeltreltoabs(rnf, Mod(nfbasistoalg(nf,v.gen[2]),P))), I=idealhnf(nfp, p, piv));
     for(j=1,#W, if(idealval(nfp,I,W[j])>0, Wv=concat(Wv,[W[j]])));
     for(j=1,#Wv, if(Wv[j].e*Wv[j].f / (v.e*v.f) == 1, nroots++));
     tgt = (if(nroots==3,2,if(nroots==1,1,0))) + if(p==2, v.e*v.f, 0);
     \\ sample points of E(L_v)
     my(Lst=List(), r=0, tries=0, M);
     my(locv(a)= my(out=[]); for(j=1,#Wv, out=concat(out, sqclass(nfp, Wv[j], a))); out);
     while(r<tgt && tries<200000, tries++;
        my(x0 = sum(k=0,poldegree(BP)-1, (random(2*p^2+1)-p^2)*y^k) / p^random(3));
        my(Px=subst(lift(P),x,x0)); Px=lift(Mod(Px, BP));
        if(Px==0, next);
        if(!nfislocalpower(nf, v, Px, 2), next);
        my(al = lift(rnfeltreltoabs(rnf, Mod(x0 - x, P))));   \\ x0 - e
        my(vec=locv(al)); listput(Lst,vec); M=Mod(matrix(#vec,#Lst,a,b,Lst[b][a]),2);
        if(matrank(M)>r, r++, listpop(Lst)));
     print("  v | ",p," (e,f)=(",v.e,",",v.f,") roots of P in L_v: ",nroots," local image dim ",r," / target ",tgt," tries ",tries);
     if(r<tgt, error("local image incomplete"));
     my(K); if(tgt==0, K=matid(#locv(1))*Mod(1,2), my(Im=Mod(matrix(#Lst[1],#Lst,a,b,Lst[b][a]),2)); K=matker(Im~)~);
     my(A=Mod(matrix(#locv(1),n,a,k,locv(gens[k])[a]),2));
     C=matconcat([C; K*A]));
  \\ real place: if one real root, alpha must be positive at the real embedding(s) of L' over the real place of L
  if(nfp.sign[1]==nf.sign[1],
     my(sg=Mod(matrix(nfp.sign[1],n,i,k,(1-nfeltsign(nfp,gens[k])[i])/2),2)); C=matconcat([C;sg]);
     print("  real places: one real root over each real place of the base -> positivity at all ",nfp.sign[1]," real places of L'"),
     print("  real conditions omitted (upper bound remains valid)"));
  for(t=1,#addq, my(PW=idealprimedec(nfp,addq[t])); for(w=1,#PW, C=matconcat([C; Mod(vector(n,k,nfeltval(nfp,gens[k],PW[w])%2),2)])));
  my(Sel=matker(C)); print("  dim Sel_2(E/L) = ",#Sel); #Sel };
