exec(open("toric_search.py").read().split("found = 0")[0])
cands = []
for w in itertools.product(range(3), repeat=9):
    if w[0] != 0: continue
    in2 = initial(I2, 2, w)
    if not contained(in2, Y[2]): continue
    in3 = initial(I3, 3, w)
    if contained(in3, Y[3]): cands.append(w)
for w in cands:
    in2 = initial(I2, 2, w); in3 = initial(I3, 3, w)
    P4s = [S for S in itertools.combinations(V, 5) if contained(in2, lin_ideal([v for v in V if v not in S], 2)) and contained(in3, lin_ideal([v for v in V if v not in S], 3))]
    # quadric cells: 6 vertices S with one binomial relation a+b=c+d inside S
    Qs = []
    for S in itertools.combinations(V, 6):
        rels = [(a, b, c, d) for (a, b) in itertools.combinations(S, 2) for (c, d) in itertools.combinations(S, 2)
                if {a, b} != {c, d} and a[0] + b[0] == c[0] + d[0] and a[1] + b[1] == c[1] + d[1] and sorted([a, b]) < sorted([c, d])]
        for (a, b, c, d) in rels:
            g = {mono(a, b): 1, mono(c, d): q - 1}
            Z = [v for v in V if v not in S]
            if contained(in2, lin_ideal(Z, 2, [(g, 2)])) and contained(in3, lin_ideal(Z, 3, [(g, 2)])): Qs.append((S, (a, b, c, d)))
    print("w =", dict(zip(V, w)))
    print("   minors' initial forms:", [ {tuple(k): v for k, v in []} ])
    print("   P4 cells:", P4s)
    print("   quadric cells:", Qs)
