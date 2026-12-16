\\ Run with GP 2.19.1: gp -fq verify_fermat_model_class_and_ray.gp
default(parisize, 100000000);

{
  my(p = 5, rel, poly, bnf, modelZ, modelD, common, xi, above, modulus);
  my(ray, indices, exponents, expected, ideals, symbols, vectors = List());
  my(counts = [], largeprime = 4114075756987162981529283750000001);
  rel = ((y+1)^p+y^p-(y+z)^p-(1-z^p))/y;
  poly = polresultant(polcyclo(p,z), rel, z);
  if(poldegree(poly) != 16 || !polisirreducible(poly), error("field polynomial"));
  bnf = bnfinit(poly, 1);
  if(bnf.no != 1 || bnf.disc != 5^15*251*911*13381^2, error("field invariants"));
  if(bnfcertify(bnf) != 1, error("class group certification"));
  print("ordinary class number certified: ", bnf.no);
  modelZ = Mod(y,poly);
  modelD = 1+1/modelZ;
  common = gcd(polcyclo(p,x),(modelZ+x)^p-(modelZ+1)^p-modelZ^p);
  if(poldegree(common) != 1, error("recovering the phase"));
  xi = -polcoef(common,0)/polcoef(common,1);
  if(xi^p != 1 || xi == 1, error("phase"));
  above = idealprimedec(bnf,p);
  if(#above != 1 || above[1].e != 16 || above[1].f != 1, error("place above 5"));
  for(j=1,3,
    my(k = [0,2,13][j], N = 5+(k+1)*16);
    modulus = idealpow(bnf,above[1],N);
    ray = bnrinit(bnf,modulus,1);
    indices = select(r->ray.cyc[r]%p == 0,[1..#ray.cyc]);
    exponents = vector(#indices,r,valuation(ray.cyc[indices[r]],p));
    expected = concat(vector(3,r,k+2),vector(6,r,k+1));
    if(exponents != expected, error("ray invariants"));
    if(k,
      my(items = if(k==2,vector(5,i,1-125*xi^(i-1)*modelD),[1-(125*modelD)^5]));
      for(i=1,#items,
        my(v = bnrisprincipal(ray,items[i],0));
        if(vecmin(vector(#indices,r,valuation(v[indices[r]],p))) != k,
           error("principal ideal depth"))
      )
    );
    print("ray modulus ", N, " elementary exponents ", exponents)
  );
  for(i=0,4,
    my(row = 1-125*xi^i*modelD, localvalues = []);
    ideals = idealfactor(bnf,row);
    counts = concat(counts,matsize(ideals)[1]);
    for(j=1,matsize(ideals)[1],
      my(q = ideals[j,1], residue = nfmodprinit(bnf,q), v = bnrisprincipal(ray,q,0));
      my(w = nfmodpr(bnf,xi,residue), power = (q.p^q.f-1)/5);
      if(ideals[j,2] != 1 || q.f != 1 || !isprime(q.p), error("prime or multiplicity"));
      symbols = apply(a->fflog(nfmodpr(bnf,a,residue)^power,w,p),
                      [1+2*modelZ,modelZ^4/(5*(1/xi-1))]);
      localvalues = concat(localvalues,[symbols]);
      listput(vectors,vector(#indices,r,v[indices[r]]%p)~);
      if(i==4 && (q.p != largeprime || symbols != [0,0]), error("one-prime row"))
    );
    if(vecsum(localvalues)%p != [0,0], error("row residue sum"));
    print("row ", i, " symbols ", localvalues)
  );
  if(counts != [5,3,4,2,1], error("support counts"));
  my(matrixF = Mod(1,p)*Mat(Vec(vectors)));
  for(j=1,matsize(matrixF)[2],
    my(rest = select(t->t!=j,[1..matsize(matrixF)[2]]));
    if(matrank(vecextract(matrixF,[1..#indices],rest)) != 9, error("support rank"))
  );
  print("all 15 single deletions have rank 9")
}
