"""Greedy shooting plan with no fixed seed: returns (steps, seeds)."""
def plan(rooms, pre=()):
    nseg = max(max(r) for r in rooms) + 1
    def propagate(known, used, steps):
        ch = True
        while ch:
            ch = False
            for ri, r in enumerate(rooms):
                if ri in used: continue
                unk = [j for j in range(4) if r[j] not in known]
                if len(unk) == 1:
                    known.add(r[unk[0]]); used.add(ri); steps.append((ri, r[unk[0]], unk[0])); ch = True
                elif not unk:
                    used.add(ri); steps.append((ri, None, None)); ch = True
    known = {0, 1, 2, 3}; used = set(); steps = []; seeds = []
    for c in pre:
        known.add(c); steps.append((None, c, 'pin'))
    propagate(known, used, steps)
    while len(known) < nseg:
        best = None
        for c in range(4, nseg):
            if c in known: continue
            kk = set(known) | {c}; uu = set(used); st = []
            propagate(kk, uu, st)
            if best is None or len(kk) > best[0]: best = (len(kk), c)
        c = best[1]; seeds.append(c); known.add(c); steps.append((None, c, None)); propagate(known, used, steps)
    return steps, seeds
