"""Independent finite checks for The first loss of relative entropy ...
Run with Python >= 3.10 and assertions enabled. No external modules required.
The Taylor and code calculations use exact arithmetic. The graph bracket
uses 72-place decimal arithmetic and a negligible exponential-series tail.
It illustrates the expansion and is not an interval-arithmetic certificate.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Please run without -O.")

def mat(A):
    return [[F(x) for x in row] for row in A]

def T(A):
    return list(map(list, zip(*A)))

def scale(a, A):
    return [[a*x for x in row] for row in A]

def plus(*args):
    return [[sum(xs) for xs in zip(*rows)] for rows in zip(*args)]

def mul(A, B, *C):
    R = [[sum(x*y for x,y in zip(row, col)) for col in T(B)] for row in A]
    return mul(R, *C) if C else R

def eye(n):
    return mat([[i == j for j in range(n)] for i in range(n)])

def inverse(A):
    n = len(A)
    X = [r+s for r,s in zip(A, eye(n))]
    for j in range(n):
        p = next(i for i in range(j,n) if X[i][j])
        X[j],X[p] = X[p],X[j]
        X[j] = [x/X[j][j] for x in X[j]]
        for i in range(n):
            if i != j:
                X[i] = [a-X[i][j]*b for a,b in zip(X[i], X[j])]
    Y = [row[n:] for row in X]
    assert mul(A,Y) == eye(n)
    return Y

def qubit(decay):
    # A diagonal phase change makes the Hamiltonian drift real (nu=2).
    # Build Choi coefficients from powers of the Liouville generator.
    I = eye(2)
    Z = mat([[1,0],[0,-1]])
    A = mat([[0,-1],[1,0]])
    R = mat([[0,1],[0,0]])
    X = plus(R,T(R))
    L = R if decay else Z
    G = plus(A, scale(-F(1,2),mul(T(L),L)))
    assert plus(G,T(G),mul(T(L),L)) == scale(0,I)

    def master(B):
        return plus(mul(G,B),mul(B,T(G)),mul(L,B,T(L)))

    order = 5
    E = [I]
    for k in range(1,order+1):
        E.append(scale(-F(1,k),mul(G,E[-1])))
    J = [scale(0,eye(4)) for _ in E]
    for i,j in product(range(2),repeat=2):
        a = scale(0,I)
        a[i][j] = F(1)
        P = [a]
        for k in range(1,order+1):
            P.append(scale(F(1,k),master(P[-1])))
        for k in range(order+1):
            h = plus(*(mul(E[r],P[s],T(E[k-r-s]))
                       for r in range(k+1) for s in range(k-r+1)))
            for b,c in product(range(2),repeat=2):
                J[k][2*b+i][2*c+j] = h[b][c]
    # Unnormalized test vectors. Thus the (I,I) entry at time zero is 4.
    B = [I,R,Z,T(R)] if decay else [I,Z,X,A]
    w = [0,1,3,5] if decay else [0,1,3,4]
    U = [sum(b,[]) for b in B]
    coeff = [mul(U,j,T(U)) for j in J]
    H = scale(0,eye(4))
    for i,j in product(range(4),repeat=2):
        for k,M in enumerate(coeff):
            if 2*k < w[i]+w[j]:
                assert M[i][j] == 0
            elif 2*k == w[i]+w[j]:
                H[i][j] = M[i][j]
    assert H == T(H)
    assert H[0] == [4,0,0,0]
    if decay:
        c = [1,2,-1]
        assert [r[1:] for r in H[1:]] == [
            [F(c[i]*c[j],1+i+j) for j in range(3)] for i in range(3)]
        M = inverse(H)
        fixed = M[2][2]
        best = fixed-M[2][3]**2/M[3][3]
        assert fixed == 48 and best == 3
        print("decay, nu=2: r=3, b=1/3, fixed last row b=1/48 (exact)")
    else:
        assert H == mat([[4,0,0,0],[0,4,-4,0],
                         [0,-4,F(16,3),0],[0,0,0,F(4,3)]])
        assert H[3][3]/2 == F(2,3)
        assert 4*H[3][3] == F(16,3)
        print("dephasing, nu=2: r=4, b=16/3 (exact)")

edges = [(0,2),(0,3),(1,3),(2,1),(3,0)]

def graph():
    # Row convention for the walk. Compute shortest multiplicities directly.
    A = mat([[(i,j) in edges for j in range(4)] for i in range(4)])
    powers = [eye(4)]
    for _ in range(3):
        powers.append(mul(powers[-1],A))
    dist = [[next(k for k,P in enumerate(powers) if P[i][j])
             for j in range(4)] for i in range(4)]
    assert dist == [[0,2,1,1],[2,0,3,1],[3,1,0,2],[1,3,2,0]]
    assert all(powers[dist[i][j]][i][j]==1 for i,j in product(range(4), repeat=2))
    print("directed graph: 12 unique off-diagonal shortest paths (exact)")
    # Independently compute t^2 / beta as a min-max of quadratic forms.
    # A trial density gives a lower beta bound. Averaging the constraints
    # with trial dual weights gives an upper beta bound (Cauchy-Schwarz).
    with localcontext() as ctx:
        ctx.prec=72
        conv = lambda x: D(x.numerator)/D(x.denominator)
        deg = [conv(sum(row)) for row in A]
        B = [[conv(A[i][j])+(2-deg[i] if i==j else 0)
              for j in range(4)] for i in range(4)]
        P = [[D(i==j) for j in range(4)] for i in range(4)]
        U = P
        walks = [P]
        for _ in range(30):
            U = mul(U,B)
            walks.append(U)
        c = 2/D(3).sqrt()
        for k in (2,4,6,8):
            u = D(10)**(-k)
            t = u*u
            P = scale((-2*t).exp(),plus(*(scale(t**n/factorial(n),M)
                       for n,M in enumerate(walks))))
            assert all(abs(sum(row)-1)<D('1e-64') for row in P)
            v2 = [(-(d+1)*t).exp() for d in deg]
            h = [P[j][j]-v2[j] for j in range(4)]
            den = 1+sum(v/w for v,w in zip(v2,h))
            inv_diag = [(1-v/(w*den))/w for v,w in zip(v2,h)]
            a = [[t*t*(inv_diag[i] if i==j else 1/P[i][j])
                  for j in range(4)] for i in range(4)]
            m = (D(1)/2+t/6).sqrt()
            z = u/D(6).sqrt()
            v = [t/(6*m),z,z,1/(2*m)]
            lam = [0,z,m,z]
            low = sum(v)**2 / max(sum(x*y*y for x,y in zip(row,v)) for row in a)
            high = sum(sum(lam)/sum(x*y for x,y in zip(col,lam)) for col in T(a))
            assert low <= high
            lp,hp = ((b-D('0.5'))/u for b in (low, high))
            assert max(abs(lp-c),abs(hp-c)) < 10*u
            print("  t=1e-%d, scaled correction bounds %.10f, %.10f" % (2*k,lp,hp))

def codes():
    cases = sparse = 0
    q = F(1,256)
    for cols in product(range(1,8),repeat=4):
        # Enumerate all binary errors for the 3-by-4 matrix.
        fs = [[] for _ in range(8)]
        for bits in product((0,1),repeat=4):
            s = 0
            for h,b in zip(cols,bits):
                if b:
                    s ^= h
            fs[s].append(sum(bits))
        if not all(fs):
            continue
        cases += 1
        sparse += (max(sum((h>>i)&1 for h in cols) for i in range(3)) <= 3)
        lengths = list(map(min,fs))
        R = max(lengths)
        counts = [lst.count(l) for lst,l in zip(fs,lengths)]
        # Independently count ordered paths on the paired Pauli Cayley graph.
        steps = list(cols)+[8*h for h in cols]
        d = {0:0}
        ways = {0:1}
        for x in range(7):
            for s in [s for s in d if d[s]==x]:
                for a in steps:
                    y = s^a
                    if y not in d:
                        d[y] = x+1
                        ways[y] = 0
                    if d[y] == x+1:
                        ways[y] += ways[s]
        assert len(d)==64 and max(d.values())==2*R
        for i,j in product(range(8), repeat=2):
            k = i+8*j
            assert d[k] == lengths[i]+lengths[j]
            assert ways[k] == factorial(d[k])*counts[i]*counts[j]
        b = (64/sum(F(c)**-1 for c,l in zip(counts,lengths) if l==R))**2
        assert b == 8**4/sum(F(factorial(2*R),ways[k]) for k in d if d[k]==2*R)
        # Paired probability convolution vs error-by-error calculation.
        p = [sum(q**w*(1-q)**(4-w) for w in lst) for lst in fs]
        z = [1]+[0]*63
        for step in steps:
            z = [255*x+z[s^step] for s,x in enumerate(z)]
        assert all(F(x,256**8)==p[k%8]*p[k//8] for k,x in enumerate(z))
        beta = (64/sum(1/x for x in p))**2
        assert beta == 8**4/sum(F(256**8,x) for x in z)
        assert F(2)**(-30) <= beta*F(2)**(16*R) <= F(2)**30
    assert cases == 1848
    print("paired binary matrices: %d full-rank, %d also row weight <=3 (exact)" %
           (cases,sparse))

if __name__ == "__main__":
    qubit(True)
    qubit(False)
    graph()
    codes()
    print("Finite examples passed. No claim of a machine-checked general proof.")
