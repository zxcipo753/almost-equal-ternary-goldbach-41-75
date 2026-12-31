#!/usr/bin/env python3
"""Exact, dependency-free checks for the finite estimates in the paper.
All endpoint decisions use integers or Fraction. No floating-point integrator.
"""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import combinations

def check(condition, name):
    if not condition:
        raise ArithmeticError(name)

def floor(x):
    return x.numerator // x.denominator

def ceil(x):
    return -floor(-x)

def decimal(n, digits=10):
    sign = "-" if n < 0 else ""
    s = str(abs(n)).rjust(digits+1, '0')
    return sign + s[:-digits] + '.' + s[-digits:]

def interval(label, lo, hi, digits=10):
    check(lo <= hi, label)
    scale = 10 ** digits
    print(label, '[' + decimal(floor(scale*lo), digits) + ', ' +
          decimal(ceil(scale*hi), digits) + ']')

def log_bounds(r):
    check(1 < r < 3, 'log range')
    x = (r-1)/(r+1)
    # log(r) = 2 arctanh(x). Bound the omitted positive tail geometrically.
    n = 36
    s = sum(2*x**(2*j+1)/(2*j+1) for j in range(n))
    return s, s + 2*x**(2*n+1)/((2*n+1)*(1-x*x))

# tau is the excluded endpoint. The endpoint equalities below are strict
# for the actual height exponent, by positive slope in tau.
tau = Q(34,75)
theta = 1-tau
z = Q(9325,100000)
y = Q(226,1000)
gap = Q(1,10**8)
s1 = Q(453,1000)
s0 = s1-gap
eta = Q(1,10**6)
cut = Q(45335,100000)
c = 1-2*tau
# k, support left, plateau left, plateau right, support right
bands = [(k,a-gap,a,b,b+gap) for k,a,b in
         [(6,Q(128,1000),Q(1745,10000)),(8,Q(118,1000),Q(126,1000))]]

def algebra():
    print('theta >', theta, 'height <',tau, 'z =',z, 'y =',y)
    check(theta == Q(41,75) and 2*y < s0 < s1 < cut and tau < cut, 'cut for Type I')
    check(11*z>1 and 10*z<1, 'at most ten primes in support')
    for j in range(11):
        check(1-j+j*(j-1)//2-Q(3,10)*j*(j-1)*(j-2)/6 >= 0,
              'pointwise triple subtraction')
    check(2*cut+8*eta < 1, 'three log-saving atoms')
    check(c>20*eta,'at most four active atoms')
    check(cut + z + 10*eta < 1-tau, 'room for a small factor')
    check(2*cut + z + 10*eta < 1, 'greedy split')
    check(5*eta < c, 'small blocks')
    print('Type I exponent <=',1-cut, 'Type II split from',cut,'to',cut+z)
    # A strict crossing. The first GM branch and the second GM branch
    # are handled separately, with B <= 5*tau - 2.
    b = 5*tau-2
    check(0 < b < tau, 'bound for B')
    check(17*tau+b < 8, 'one first branch at a crossing')
    check(5*b+tau < 2, '2 beta_i < B/2')
    check((11*tau-2)/16 == 2*c and Q(11,16)+4>0, 'square, first endpoint and slope')
    check(Q(13,2)*b+tau-2 == 2*c, 'square, endpoint')
    check(Q(13,2)*5+1+4==Q(75,2)>0, 'strict for smaller tau')
    # f(w) is bounded by the greater of the two intersections with the
    # decreasing mean-value line. Each envelope is increasing on [2/5,1/2].
    # First envelope < w by a linear test. Second by a quadratic test.
    w = Q(2,5)
    check(10*tau < 3+4*w, 'first intersection')
    check(w*(8*w-Q(3,2)) == tau*(10*w-Q(5,2)), 'second intersection endpoint')
    check(10*w-Q(5,2)>0,'strict for smaller tau')
    check(16*w-Q(3,2)-10*tau > 0, 'quadratic increasing')
    check(z < Q(1,10), 'small factor length')
    # Check the intersection formula in each exceptional case.
    for k,l,a,d,h in bands:
        r = k//2-1
        w = Q(r,k)
        e1 = 10*w*tau/(3+4*w)/r
        e2 = (10*w-Q(5,2))*tau/(8*w-Q(3,2))/r
        m = max(e1,e2)
        check(m == (5*tau/13 if k == 6 else 5*tau/18), 'individual cap')
        low = 1-(k-1)*m
        check(l < a < low <= m < d < h, 'cutoff interior')
        check(1-(k//2)*m-10*eta > tau, 'balanced halves')
        check(2*low > max(row[-1] for row in bands), 'no doubled singleton')
        check(5*eta < low, 'positive shares are free factors')
        interval('possible factor exponents k='+str(k),low,m)
        for j,L,A,D,H in bands:
            if k != j:
                check(m < L or low > H, 'band separation')
        check(-Q(1,k) + Q(2,k)/2 == 0, 'log coefficient')
    check((1-Q(1,1)/Q(30,13)) == Q(17,30)>Q(11,20), 'explicit formula')
    check(Q(30,13)*(1-theta)-1==Q(3,65), 'zero density overshoot at endpoint')
    # W-trick at 2, and at odd primes via 1 + b + (a-1-b).
    for p in (2,3,5,7,11,13):
        check({(1+b+d)%p for b in range(1,p) for d in range(1,p)}
              == ({1} if p==2 else set(range(p))), 'CRT test')

def old_new_boundary():
    """Control for the estimates actually used, not existence of polynomials.
    Five equal atoms. Checking r=1,2 suffices because r>=3 has 2r*b>=B.
    """
    def tests(height,total,r):
        a=Q(r,5)
        beta=total*a
        mean=2*beta+max(0,height-a)
        old=max(2*beta,height-2*a+6*beta)
        gm=max(2*beta,4*beta-Q(2,5)*a,height+4*beta-Q(8,5)*a)
        fourth=height-Q(2,5)+4*total/5
        return mean,old,gm,fourth
    for t,B in [(Q(9,20),Q(1,4)),(Q(34,75),Q(4,15))]:
        check(B<t and 6*B/5>B,'r >= 3')
        for r in (1,2):
            m,h,g,f=tests(t,B,r)
            check(f==B and min(m,h)>=B, 'five equal factors, old')
            if r==2:
                check(m==B, 'balanced pair at equality')
            if t==Q(9,20) and r==2:
                check(h==B and g==Q(6,25)<B, 'strict GM saving')
            else:
                check(g>=B,'no GM exclusion by this power')
            if t==Q(34,75) and r==2:
                check(g==B, 'excluded endpoint sharp for these tests')
        print('five-factor test, tau =',t,'B =',B,
              'pair (mean, Huxley, GM) =',*[str(x) for x in tests(t,B,2)[:3]])
    # The five-equal-factor obstruction where the height endpoint occurs
    # is reached at the w=2/5 maximum of the second term.
    check(Q(9,20)*Q(8,9)==Q(2,5),'Huxley envelope')
    check(1-Q(9,20)==Q(11,20) and 1-Q(34,75)==Q(41,75),'cutoffs')

def finite_controls():
    # Concatenation into slots: enumerate all ordered compositions and
    # multiply the actual logarithmic coefficients for their slot sizes.
    for k,_,_,_,_ in bands:
        tot=Q((-1)**(k-1),k)
        count=survive=0
        for j,l,a,b,h in bands:
            for cuts in combinations(range(1,k),j-2):
                count+=1
                points=(0,)+cuts+(k,)
                sizes=[v-u for u,v in zip(points,points[1:])]
                if not all(l<Q(r,k)<h for r in sizes[:-1]):
                    continue
                check(all(a<=Q(r,k)<=b for r in sizes[:-1]),'test outside plateau')
                survive+=1
                term=-Q(2,j)
                for r in sizes:
                    term*=Q((-1)**(r-1),r)
                tot+=term
        check(tot==0 and survive==1,'ordered slots')
        print('log cancellation k =',k,'compositions =',count,'surviving =',survive)
    # Independent small-group control for the truncated sum induction.
    for p in (2,3,5,7):
        sets=[tuple(i for i in range(p) if m>>i & 1) for m in range(1,1<<p)]
        for i,A in enumerate(sets):
            for B in sets[:i+1]:
                rep=[0]*p
                for a in A:
                    for b in B:
                        rep[(a+b)%p]+=1
                for t in range(1,min(len(A),len(B))+1):
                    check(sum(min(t,u) for u in rep)>=t*min(p,len(A)+len(B)-t),
                          'truncated sum')
    check(3**11<2**20, 'centred-prime constant at 11/20')
    check(theta<Q(547,1000)<Q(11,20),'example interior exponent')

def omega_window(left, right, n=16384):
    """Outward enclosure of omega over the entire closed window.
    Nodes j/n. L[j],U[j] enclose S*omega(j/n). For u>=2,
    u*omega(u)=1+integral_1^(u-1) omega(t) dt. At mesh knots use the
    composite trapezoid error <= length/(6*n^2) since |omega''|<=2
    on each open cell. Between knots the interpolation error is <=1/(4*n^2).
    """
    check(2 < left < right, 'omega window')
    s = 10**18
    end = ceil(right*n)
    L,U = [0]*(end+1),[0]*(end+1)
    for j in range(n,2*n+1):
        L[j]=s*n//j
        U[j]=(s*n+j-1)//j
    # lsum, usum are twice the running sum of trapezoid heights.
    lsum=usum=0
    for j in range(2*n+1,end+1):
        i=j-n
        lsum+=L[i-1]+L[i]
        usum+=U[i-1]+U[i]
        den=6*n*n*j
        err=(j-2*n)*s
        L[j]=(6*n**3*s+3*n*n*lsum-err)//den
        U[j]=(6*n**3*s+3*n*n*usum+err+den-1)//den
        check(0 < L[j] <= U[j] <= s, 'Buchstab ordering')
    start=floor(left*n)
    e=Q(1,4*n*n)
    return Q(min(L[start:]),s)-e, Q(max(U[start:]),s)+e

def simplex(s, starts, degree=70):
    """Integral of product dv_i/v_i above starts, sum v_i <= s.
    v_i = a_i + S*x_i.  S/(a_i+S*x_i) is a geometric series in
    lambda_i*(1-x_i). Integrate polynomial products on the unit simplex.
    """
    S=s-sum(starts)
    check(S>0, 'nonempty simplex')
    coeff,den,relative=[1],1,Q(1)
    for a in starts:
        lam=S/(a+S)
        u,v=lam.numerator,lam.denominator
        check(0<lam<1, 'simplex convergence')
        relative *= 1-lam**(degree+1)
        # Coefficients in x^k, multiplied by k! and by v^(degree+1).
        poly=[0]*(degree+1)
        for r in range(degree+1):
            base=u**(r+1)*v**(degree-r)
            for k in range(r+1):
                poly[k]+=(-1)**k*comb(r,k)*base
        poly=[c*factorial(k) for k,c in enumerate(poly)]
        new=[0]*(len(coeff)+degree)
        for i,c in enumerate(coeff):
            for j,d in enumerate(poly):
                new[i+j]+=c*d
        coeff=new
        den*=v**(degree+1)
    dim=len(starts)
    value=sum(Q(c,factorial(j+dim)) for j,c in enumerate(coeff))/den
    check(value>0, 'simplex sign')
    return value,value/relative

def volume(s):
    # At most one of the three coordinates can exceed y.
    check(y+2*z<s<2*y+z, 'simplex clipping')
    a,b=simplex(s,[z,z,z])
    c,d=simplex(s,[y,z,z])
    return a-3*d,b-3*c

def triple():
    v0,v1=volume(s0)[0],volume(s1)[1]
    l,h=omega_window((1-s1)/z,(1-3*z)/z)
    check(0<v0<v1, 'volume order')
    return l*v0/(20*z),h*v1/(20*z)

def lower_box(j,a,b,up,degree=112):
    """Directed moments of sum v_i against the product log measure."""
    scale=10**70
    round_out=ceil if up else floor
    mass=log_bounds(b/a)[int(up)]
    m=[round_out(scale*mass)]+[round_out(scale*(b**k-a**k)/k)
                                for k in range(1,degree+1)]
    r=m
    for _ in range(1,j):
        r=[sum(comb(k,i)*r[i]*m[k-i] for i in range(k+1))
           for k in range(degree+1)]
    value=Q(sum(r),scale**j)
    if up:
        value+=mass**j*(j*b)**(degree+1)/(1-j*b)
    return value

def density():
    # Tensor product interval bounds. The exact measure du/u of each
    # coordinate is enclosed independently. The nonconstant parts of
    # the integrands are enclosed on the entire integration box.
    r,R=log_bounds(y/z)
    contributions=[]
    for j in range(3):
        if not j:
            l,h=omega_window(1/z-Q(1,16384),1/z+Q(1,16384))
        else:
            l,h=omega_window((1-j*y)/z,(1-j*z)/z)
        check(Q(55,100)<l<h<Q(57,100), 'omega range')
        factor=Q(1,2) if j==2 else Q(1)
        a,b=l*r**j*factor/z,h*R**j*factor/z
        contributions.append((a,b) if j!=1 else (-b,-a))
        interval('upper weight, signed term '+str(j),*contributions[-1])
    t0,t1=triple()
    contributions.append((-t1,-t0))
    interval('upper weight, signed term 3',-t1,-t0)
    u0,u1=map(sum,zip(*contributions))
    interval('alpha+',u0,u1)
    d0=d1=Q(0)
    for k,l,a,b,h in bands:
        j=k-2
        check(j*h<1 and 1-j*h > eta, 'residual exponent')
        small=Q(2,k)*lower_box(j,a,b,False)
        large=Q(2,k)*lower_box(j,l,h,True)
        check(Q(2,k)*log_bounds(b/a)[0]**j/(1-j*a)<=small and
              large<=Q(2,k)*log_bounds(h/l)[1]**j/(1-j*h),
              'independent coarse bounds')
        d0+=small
        d1+=large
        interval('lower weight, loss k='+str(k),small,large)
    v0,v1=1-d1,1-d0
    interval('alpha-',v0,v1)
    interval('alpha- minus 5/8',v0-Q(5,8),v1-Q(5,8))
    interval('3 alpha- minus alpha+',3*v0-u1,3*v1-u0)
    interval('alpha- / alpha+',v0/u1,v1/u0)
    check(v0>Q(99,100) and u1<Q(294,100), 'strict rational buffer')
    check(3*v0>u1>0 and v0>Q(5,8), 'density')
    check(3*v0-u1>Q(3759,100000) and v0/u1>Q(33759,100000),'reported margins')
    check(v1/u0<Q(5,8), 'relative vs absolute thresholds')

if __name__ == '__main__':
    algebra()
    old_new_boundary()
    finite_controls()
    density()
    print('PASS: finite inequalities and integral enclosures only.')
