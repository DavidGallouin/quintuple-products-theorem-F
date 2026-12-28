#!/usr/bin/env python3
"""Supplementary exact checks for the ternary root criterion only.

No third-party packages. Finite tests are not a proof of a converse.
"""
from itertools import product
from math import isqrt
from random import Random

def require(condition, message):
    if not condition:
        raise AssertionError(message)

def dot(x, y):
    return sum(a*b for a, b in zip(x,y))

def char3(n):
    return {1:1, 2:-1}[n % 3]

def char4(n):
    return {1:1, 3:-1}[n % 4]

def chars(n):
    a=b=1
    for z in n:
        a*=char3(z)
        b*=char4(z)
    return a,b

def weights(n):
    a,b=chars(n)
    return -a,a*b

def residue_check():
    count=0
    S=list(product((1,5,7,11), repeat=3))
    for p in (1,5,7,11):
        for c in (1,2):
            for v in product(range(12), repeat=3):
                if (dot(v,v)-c*p)%12:
                    continue
                for n in S:
                    a,b=chars(n)
                    for k in range(12):
                        if (k*c*p-2*dot(n,v))%12:
                            continue
                        m=tuple(n_i-k*v_i for n_i,v_i in zip(n,v))
                        require(all(z%6 in (1,5) for z in m), ('support',p,c,v,n,k))
                        ma,mb=chars(m)
                        require(ma==a*(-1 if c*p%3==1 else 1), ('mod3',p,c,v,n,k))
                        require(mb==b*(-1 if c==1 else 1), ('mod4',p,c,v,n,k))
                        require(k%4==2 if c==1 else k%2==0, ('parity',p,c,v,n,k))
                        count+=1
    return count

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def triples(p,k):
    N=k*p
    for a in range(1,isqrt(N)+1):
        for b in range(a,isqrt(N-a*a)+1):
            t=N-a*a-b*b
            c=isqrt(t)
            if c>=b and c*c==t:
                yield a,b,c

def classes(x,v,p,k,mu):
    require(dot(v,v)==k*p and all((a-mu*b)%p==0 for a,b in zip(x,v)), 'root')
    require(dot(x,v)%p==0, 'g integral')
    g=dot(x,v)//p
    r1=(sum(x)-6*g*mu)*pow(2,-1,p)%p
    return r1,(r1+3*k*mu*mu)%p

def claims(p,k,r1,r2,eps):
    if eps==1:
        if k*p%3==1:
            return {r1},{r2}
        return {r2},({r1} if k==1 else set())
    if p%3==2:
        return {r1,r2},set()
    return set(),({r1,r2} if k==1 else {r2})

def direct(x,p,eps,D):
    # Direct multiplication of factors (1 - sign*q^e), not the Watson sum.
    A=[1]+[0]*D
    for a in x:
        require(0<2*a<p, 'positive exponents required')
        for first,step,sgn in ((a,p,eps),(p-a,p,eps),(p,p,1),(p+2*a,2*p,1),(p-2*a,2*p,1)):
            for e in range(first,D+1,step):
                for i in range(D,e-1,-1):
                    A[i]-=sgn*A[i-e]
    return A

def check_series(x,v,p,k,mu):
    r1,r2=classes(x,v,p,k,mu)
    require(r1!=r2,'distinct classes')
    count=0
    for eps in (1,-1):
        A=direct(x,p,eps,30*p)
        van,even=claims(p,k,r1,r2,eps)
        for r in van:
            require(all(a==0 for a in A[r::p]),('vanishing',p,x,eps,r))
        for r in even:
            require(all(a%2==0 for a in A[r::p]),('even',p,x,eps,r))
        count+=1
    return count

def exponent(n,x,p):
    return sum(12*a*(b+1)+p*(b*b-1) for a,b in zip(x,n))

def move(n,x,v,p,k,mu,j):
    g=dot(x,v)//p
    y=tuple((a-mu*b)//p for a,b in zip(x,v))
    num=2*dot(n,v)+12*g-(12*k*mu if j==2 else 0)
    require(num%(k*p)==0,'integer map')
    t=num//(k*p)
    m=tuple(a-t*b for a,b in zip(n,v))
    return m if j==1 else tuple(-a-12*b for a,b in zip(m,y))

def affine_sample(samples):
    rng=Random(20261228)
    count=0
    for p,k,v0 in samples:
        v=tuple(a*rng.choice((-1,1)) for a in v0)
        mu=rng.randrange(1,p)
        x=tuple(mu*a+p*rng.randrange(-3,4) for a in v)
        r1,r2=classes(x,v,p,k,mu)
        for j,r in enumerate((r1,r2),1):
            for _ in range(12):
                n=[rng.choice((1,5,7,11))+12*rng.randrange(-20,21) for _ in range(3)]
                i=next(i for i,a in enumerate(x) if a%p)
                t=((2*r-sum(x)-dot(x,n))*pow(12*x[i]%p,-1,p))%p
                n[i]+=12*t
                n=tuple(n)
                m=move(n,x,v,p,k,mu,j)
                require(all(a%6 in (1,5) for a in m),'support')
                require(exponent(n,x,p)==exponent(m,x,p),'exponent')
                require(move(m,x,v,p,k,mu,j)==n,'involution')
                a,b=weights(n); aa,bb=weights(m)
                flip1=(k*p%3==1) if j==1 else (k*p%3==2)
                require(aa==a*(-1 if flip1 else 1),'positive sign')
                require(bb==b*(-1 if p%3==2 else 1),'negative sign')
                if j==2 or k==1:
                    require(m!=n,'fixed point')
                count+=1
    return count

def main():
    print('Theorem F: exact supplementary checks')
    print('Residue configurations modulo 12:',residue_check())
    samples=[(p,k,v) for p in range(7,152) if prime(p)
             for k in (1,2) for v in triples(p,k)]
    checked=sum(check_series(v,v,p,k,1) for p,k,v in samples)
    print('Sums of three positive squares, p <= 151, both signs, degree 30p:',checked)
    # Test the general root formula with nontrivial scalings and normalized
    # positive representatives. Coordinate sign changes are also applied to v.
    additional=0
    for p,k,v in samples:
        if p>71:
            continue
        mu=pow(2,-1,p)
        z=tuple(mu*a%p for a in v)
        signs=tuple(1 if 2*a<p else -1 for a in z)
        x=tuple(a if s==1 else p-a for a,s in zip(z,signs))
        w=tuple(a*s for a,s in zip(v,signs))
        additional+=check_series(x,w,p,k,mu)
    print('Scaled roots (normalized positive lifts), p <= 71, both signs, degree 30p:',additional)
    print('Affine-map tests with arbitrary signed integer lifts:',affine_sample(samples))
    print('All checks passed. These finite checks make no claim of exhaustiveness.')

if __name__=='__main__':
    main()
