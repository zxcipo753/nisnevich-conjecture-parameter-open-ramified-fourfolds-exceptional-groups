#!/usr/bin/env python3
"""Finite checks for the fourfold theorem on principal opens.

The manuscript proves the geometric and commutative algebra statements.
These calculations use integer root data, finite flags and truncated rings.
No data files or third-party imports are needed.
"""
from fractions import Fraction
from itertools import combinations, product


def check(test, msg):
    if not test:
        raise AssertionError(msg)


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


def edges(n):
    return {(0, 3)} | {(i, i + 1) for i in range(1, n-1)}


def adjacent(n, i, j):
    return (min(i, j), max(i, j)) in edges(n)


def neighbours(n, i):
    return [j for j in range(n) if adjacent(n, i, j)]


def pairing(v, i):
    return 2*v[i] - sum(v[j] for j in neighbours(len(v), i))


def reflect_root(v, i):
    u = list(v)
    u[i] -= pairing(v, i)
    return tuple(u)


def reflect_coweight(v, i):
    u = list(v)
    for j in neighbours(len(v), i):
        u[j] += v[i]
    u[i] = -v[i]
    return tuple(u)


def to_dominant(v, allowed=None):
    if allowed is None:
        allowed = range(len(v))
    path = []
    while True:
        i = next((j for j in allowed if v[j] < 0), None)
        if i is None:
            return v, path
        v = reflect_coweight(v, i)
        path.append(i)
        check(len(path) <= 120, 'chamber walk did not terminate')


def act(v, word):
    for i in word:
        v = reflect_coweight(v, i)
    return v


def roots(n):
    known = {unit(n, i) for i in range(n)}
    stack = list(known)
    while stack:
        r = stack.pop()
        for i in range(n):
            s = reflect_root(r, i)
            if s not in known:
                known.add(s)
                stack.append(s)
    pos = {r for r in known if min(r) >= 0}
    check(len(pos) == {6:36, 7:63, 8:120}[n], 'root count')
    check(known == pos | {tuple(-v for v in r) for r in pos}, 'mixed sign')
    for r in pos:
        check(sum(r[i]*pairing(r,i) for i in range(n)) == 2, 'root norm')
        for j in range(n):
            if r[j] and r != unit(n, j):
                check(any(r[k] > int(k == j) and pairing(r, k) == 1
                          and tuple(a-b for a,b in zip(r,unit(n,k))) in pos
                          for k in range(n)), 'fundamental tangent string')
    return pos


def chain(n, nodes):
    nodes = set(nodes)
    if not nodes:
        return False
    degrees = [len(nodes.intersection(neighbours(n, i))) for i in nodes]
    return max(degrees) <= 2 and sum(degrees) == 2*(len(nodes)-1)


def carriers(n, b):
    states = [frozenset(d) for d in combinations(range(n), b) if chain(n,d)]
    goal = frozenset(range(1, b+1))
    dist = {goal: 0}
    for _ in states:
        for s in states:
            for t in states:
                if t in dist and len(s|t) == b+1 and chain(n, s|t):
                    dist[s] = min(dist.get(s, 1000), dist[t]+1)
    check(len(dist) == len(states), 'carrier graph')
    for s in states:
        check(any(s <= set(d) and chain(n,d) for d in combinations(range(n),3)),
              'no stabilizing A3')
    return max(dist.values())


def ray_type(v):
    check(v.count(1) == 1 and v.count(0) == len(v)-1, 'nonfundamental ray')
    return v.index(1)


def sector(n, roots_pos, j, left, right):
    def vec(x):
        return (x[0],) + tuple(-x[1] if i == j else 0 for i in range(1,n))
    a, b = vec(left), vec(right)
    for r in roots_pos:
        check((left[0]*r[0]-left[1]*r[j])*(right[0]*r[0]-right[1]*r[j]) >= 0,
              'wall between rays')
    _, w = to_dominant(tuple(x+y for x,y in zip(a,b)))
    l, h = ray_type(act(a,w)), ray_type(act(b,w))
    check(l != h and chain(n, set(range(n))-{l,h}), 'sector Levi')
    return l, h


def crossing(n, left, mid, right):
    rest = set(range(n))-{mid}
    dom, _ = to_dominant(tuple(-a for a in unit(n,left)), sorted(rest))
    check([dom[k] for k in sorted(rest)] == [int(k == right) for k in sorted(rest)],
          'wrong opposition in residue')
    if mid == 0:
        check({left,right} == {1,n-1}, 'A endpoint')
        return 'A'+str(n-1)
    if mid == 2 or (n == 6 and mid == 4):
        isolated = 1 if mid == 2 else n-1
        check(left == right == isolated and chain(n, rest-{isolated}), 'isolated')
        for b in (1,2):
            check(any(chain(n,d) and chain(n,set(d)|{mid,isolated})
                      for d in combinations(sorted(rest-{isolated}),b)), 'isolated bridge')
        return 'I'
    if mid == 1 or (n == 6 and mid == 5):
        spins = {0,2} if mid == 1 else {0,4}
        check({left,right} <= spins, 'spin type')
        return 'D'+str(n-1)
    if n >= 7 and mid == n-1:
        check(left == right == 0, 'exceptional opposition')
        return 'E'+str(n-1)
    raise AssertionError(('unhandled crossing',n,left,mid,right))


def gallery(n, pos, half):
    # Plane a*lambda_0 - d*lambda_j. A ray (a,d) has slope a/d.
    j = 1 if half or n > 6 else 5
    check(chain(n, set(range(n))-{0,j}), 'common zero set')
    slopes = sorted({Fraction(r[j], r[0]) for r in pos if r[0]}, reverse=True)
    expected_slopes = ([Fraction(1), Fraction(1,2)] if n < 8 else
                       [Fraction(1), Fraction(2,3), Fraction(1,2), Fraction(1,3)])
    check(slopes == expected_slopes + [Fraction(0)], 'wall slopes')
    rays = [(1,0)] + [(q.numerator,q.denominator) for q in slopes]
    check(rays[-1] == (0,1), 'missing second axis')
    if half:
        rays.append((-1,0))
    types = [sector(n, pos,j,l,r) for l,r in zip(rays,rays[1:])]
    check(all(l[1] == r[0] for l,r in zip(types,types[1:])), 'wall type')
    marks = [types[0][0]]+[u[1] for u in types]
    expected = {(6,True):"05450",(6,False):"0121",
                (7,True):"06010",(7,False):"0601",
                (8,True):"0701210",(8,False):"070121"}
    check(''.join(map(str,marks)) == expected[n,half], 'arc table')
    check(marks[0] == 0 and marks[-1] == (0 if half else 1), 'end types')
    if not half:
        check(marks[-2] in (0,2), 'final spin')
        # Any word of length <=2 lies in W_{omit 0} W_{omit j}
        # by a cut or an interchange of commuting generators.
        for k in range(3):
            for w in product(range(n), repeat=k):
                variants = [w]
                if k == 2 and not adjacent(n,*w):
                    variants.append(w[::-1])
                check(any(0 not in u[:h] and j not in u[h:]
                          for u in variants for h in range(k+1)), 'low Bruhat cell')
    labels = [crossing(n,*marks[i-1:i+2]) for i in range(1,len(marks)-1)]
    print('E%d %-4s j=%d   rays %s   types %s   crossings %s' %
          (n,'half' if half else 'open',j,' '.join('%d/%d'%r for r in rays),
           ''.join(map(str,marks)),','.join(labels) or '-'))
    return labels


def a_bound(r, b):
    # At most seven stars of a fixed line or hyperplane.
    return 0 if r == b else 7**(r-b-1)


def d_bound(r, b):
    # Two changes of refinement before passing to the orthogonal quotient,
    # and at most one more inside the target spin vertex.
    if r == 3:
        return a_bound(3,b)
    return 3*a_bound(r-1,b)+d_bound(r-1,b)


def gallery_bounds(n, b, half, opbounds, labels):
    def cost(label):
        if label == 'I':
            return 2*a_bound(n-2,b)+a_bound(b+2,b)
        key, m = label[0], int(label[1:])
        if key == 'A':
            return a_bound(m,b)
        if key == 'D':
            return d_bound(m,b)
        return opbounds[m,b]
    return (a_bound(n-1,b)+sum(cost(t) for t in labels)
            + (a_bound(n-1,b) if half else d_bound(n-1,b)))


def matrix_jets():
    # Single-row equation (x,y,z,0,0) over the finite quotient
    # Z/(2^k)[y,z]/(y^k,z^k), with x=2, m=(2,y,z).
    # Test membership, m-adic precision, and failure at insufficient precision.
    k = 8
    mod = 1 << k
    def polynomial(*terms):
        d = {}
        for a,i,j in terms:
            if 0 <= i < k and 0 <= j < k:
                d[i,j] = (d.get((i,j),0)+a) % mod
        return {u:v for u,v in d.items() if v}
    def add(*args):
        return polynomial(*[(a,i,j) for p in args for (i,j),a in p.items()])
    def mul(p,q):
        return polynomial(*[(a*b,i+u,j+v) for (i,j),a in p.items()
                            for (u,v),b in q.items()])
    def neg(p):
        return polynomial(*[(-a,i,j) for (i,j),a in p.items()])
    def order(p):
        return min([1000]+[i+j+(a & -a).bit_length()-1 for (i,j),a in p.items()])
    def dot(u,v):
        return add(*(mul(a,b) for a,b in zip(u,v)))
    def decompose(p):
        groups = [[],[],[]]
        for (i,j),a in p.items():
            if a % 2 == 0:
                groups[0].append((a//2,i,j))
            elif i:
                groups[1].append((a,i-1,j))
            else:
                check(j>0,'constant term')
                groups[2].append((a,i,j-1))
        return [polynomial(*g) for g in groups]
    one = polynomial((1,0,0))
    x,y,z = [polynomial(t) for t in ((2,0,0),(1,1,0),(1,0,1))]
    base = [x,y,z,{},{}]
    total = 0
    for q in range(1,6):
        for seed in range(1,17):
            old = [y,neg(x),{},one,{}]
            check(not dot(base,old),'initial kernel')
            delta = [polynomial((seed+h,i,q+1-i), (2**(q+1),0,0))
                     for h,i in enumerate((0,1,2,q+1,q))]
            row = [add(a,d) for a,d in zip(base,delta)]
            new = old[:]
            for _ in range(3*k+1):
                err = dot(row,new)
                if not err:
                    break
                corr = decompose(err)+[{},{}]
                new = [add(v,neg(c)) for v,c in zip(new,corr)]
                check(order(dot(row,new)) > order(err),'correction progress')
            check(not dot(row,new),'lifted kernel')
            check(all(order(add(u,neg(v))) >= q for u,v in zip(old,new)), 'precision')
            check(new[3] == one,'lost line')
            total += 1
    # Perturbing the zero fourth coefficient by y^q cannot keep the
    # fourth basis vector modulo m^q since the other coefficients lie in m.
    for q in range(1,6):
        perturbed = [x,y,z,polynomial((1,q,0)),{}]
        old = [{},{},{},one,{}]
        new = [{},neg(polynomial((1,q-1,0))),{},one,{}]
        check(order(dot(perturbed,old)) == q, 'initial error order')
        check(not dot(perturbed,new), 'one-power correction')
        check(order(new[1]) == q-1, 'sharp loss')
    check(total == 80, 'single-row totals')
    return total


def moving_jets():
    # Ramified ring Z/(2^8)[X,Y,Z]/(X^2-2,Y^8,Z^8).
    # A dictionary key (e,i,j) denotes X^e Y^i Z^j with e in {0,1}.
    k = 8
    mod = 2**k

    def term(a, e=0, i=0, j=0):
        a = a * 2**(e//2) % mod
        return {(e%2,i,j):a} if a and max(i,j)<k else {}

    def add(*ps):
        out = {}
        for p in ps:
            for t,c in p.items():
                out[t] = (out.get(t,0)+c)%mod
        return {t:c for t,c in out.items() if c}

    def mul(p,q):
        return add(*(term(a*b,e+f,i+u,j+v) for (e,i,j),a in p.items()
                     for (f,u,v),b in q.items()))

    def sub(p,q):
        return add(p, {t:-a for t,a in q.items()})

    def order(p):
        return min([1000]+[sum(t)+2*((a & -a).bit_length()-1) for t,a in p.items()])

    def dot(u,v):
        return add(*(mul(a,b) for a,b in zip(u,v)))

    def scale(u,p):
        return [mul(a,p) for a in u]

    def minus(u,v):
        return [sub(a,b) for a,b in zip(u,v)]

    def divide(p):
        # Write p as X*w_0 + Y*w_1 + Z*w_2, by monomials.
        parts = [[],[],[]]
        for (e,i,j),a in p.items():
            if e:
                parts[0].append(term(a,0,i,j))
            elif a%2 == 0:
                parts[0].append(term(a//2,1,i,j))
            elif i:
                parts[1].append(term(a,0,i-1,j))
            else:
                check(j>0, 'constant term in moving jet')
                parts[2].append(term(a,0,i,j-1))
        return [add(*group) for group in parts] + [{},{}]

    def wedge(u,v):
        return [sub(mul(u[i],v[j]),mul(u[j],v[i])) for i,j in combinations(range(3),2)]

    def matvec(matrix,v):
        return [dot(row,v) for row in matrix]

    def outer(a,b):
        return [scale(b,t) for t in a]

    x,y,z = term(1,1),term(1,0,1),term(1,0,0,1)
    check(mul(x,x)==term(2) and order(term(2))==2, 'ramification relation')
    a = [x,y,z]
    b = a + [{},{}]
    m = outer(a,b)
    total = steps = 0
    for n,seed in product(range(3,7),range(1,9)):
        # Vary both factors with a nonconstant column direction and kernel.
        aa = [add(x,term(1,0,0,n)),add(y,term(seed,n)),z]
        bb = [add(x,term(seed,n)),add(y,term(1,0,n-1,1)),
              add(z,term(seed,0,1,n-1)),term(1,0,n),term(1,0,0,n)]
        mm = outer(aa,bb)
        check(min(map(order,wedge(a,aa))) == n+1, 'column variation')
        check(min(order(e) for row,old in zip(mm,m) for e in minus(row,old))==n+1,
              'matrix precision')
        v0 = [y,sub({},x),{},term(1),{}]
        check(not any(matvec(m,v0)), 'old kernel')
        v = v0[:]
        for it in range(40):
            err = matvec(mm,v)
            if not any(err):
                break
            s = min(map(order,err))
            e = dot(bb,v)
            t = scale(minus(aa,a),e)
            check(not any(wedge(aa,err)), 'new column incidence')
            check(not any(wedge(a,minus(err,t))), 'old column incidence')
            check(min(map(order,t)) >= s+n-1, 'small transverse part')
            if not it:
                check(any(wedge(a,err)), 'transverse change not detected')
            w = divide(e)
            check(matvec(m,w)==minus(err,t), 'old matrix correction')
            v = minus(v,w)
            nxt = matvec(mm,v)
            check(nxt == [add(u,d) for u,d in zip(t,minus(matvec(m,w),matvec(mm,w)))],
                  'error identity')
            check(min(map(order,nxt)) >= min(1000,s+n-1), 'increase of order')
            steps += 1
        check(not any(matvec(mm,v)) and not dot(bb,v), 'new kernel')
        check(min(map(order,minus(v,v0))) >= n-1 and v[3]==term(1), 'retained precision')
        total += 1
    check((total,steps) == (32,131), 'moving-image totals')
    return total,steps


def orthogonal():
    # Hyperbolic F_2^8, fixed M=<e_i>, a=(u,v) with u.v=0, v nonzero.
    # Enumerate every such line and all ordered pairs of vectors in H.
    dot = lambda u,v: bin(u&v).count("1")%2
    pairs = lines = 0
    for u,v in product(range(16),range(1,16)):
        if dot(u,v):
            continue
        h = [w for w in range(16) if not dot(w,v)]
        new = {(w,0) for w in h} | {(w^u,v) for w in h}
        check(len(h)==8 and len(new)==16, "exchange dimension")
        check(all(not dot(i,j) for i,j in new), "quadratic form")
        for s,t in product(h,h):
            check((s^t,0) in new and (s^t^u,v) in new, "span")
            pairs += 1
        if u==0:
            nspace = {(0,w) for w in range(16)}
            check(new & nspace == {(0,0),(0,v)}, "opposition in quotient")
        lines += 1
    check((pairs,lines) == (7680,120), 'orthogonal totals')
    return pairs,lines


def obstruction():
    out = []
    for n in (6,7,8):
        # Negative values label defective subspaces K + <e4,...,e(k+1)>.
        spaces = {k:-k for k in range(3,n)}
        for k in range(3,n):
            check(set(range(1,n))-set(spaces) == {k-2,k-1}, 'missing positions')
            check(spaces.pop(k) == -k, 'wrong dropped mark')
            spaces[k-2] = k-2
            # For l<j, the constant span e4..e(l+3) is in the old
            # defective j-space iff l+3 <= j+1.
            for i,j in combinations(sorted(spaces),2):
                if spaces[i] > 0 and spaces[j] < 0:
                    check(i+3 <= j+1,'incidence')
                check(not (spaces[i]<0 and spaces[j]>0),'inverted flags')
        check(set(spaces.values()) == set(range(1,n-2)), 'final flag')
        out.append(n-3)
    check(out == [3,4,5], 'explicit sequence lengths')
    return out


def main():
    bounds = {}
    for n in (6,7,8):
        pos = roots(n)
        half = gallery(n,pos,True)
        opened = gallery(n,pos,False)
        for b in (1,2):
            bounds[n,b] = gallery_bounds(n,b,True,bounds,half)
            start = carriers(n,b)
            finish = gallery_bounds(n,b,False,bounds,opened)
            check(start <= n-b-1, "transport bound")
            expected = {6:(802,123),7:(7152,1031),8:(64791,9272)}
            check(start+finish == expected[n][b-1], "height bound")
            print('  b=%d   transport<=%d   opposite<=%d   escape<=%d' %
                  (b,start,bounds[n,b],start+finish))
    print('Ramified moving-image examples and corrections:', moving_jets())
    print('Binary orthogonal pairs and transverse lines:', orthogonal())
    print('Explicit flag sequence lengths:', obstruction())
    print('Finite quotient correction cases:', matrix_jets())
    print('PASS: finite root, gallery, flag and jet checks only.')


if __name__ == '__main__':
    main()
