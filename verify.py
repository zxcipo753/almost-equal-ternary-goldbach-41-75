#!/usr/bin/env python3
"""Finite certificates for the equal-window theorem. Standard library only.

All decisions, including integral bounds, use integer or rational arithmetic.
This is not a verification of the analytic estimates or of Goldbach by search.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial as fac, prod


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def show(label, a, b):
    check(0 <= a <= b, label)
    def fixed(i):
        return "%d.%010d" % divmod(i, 10**10)
    print(label, "[" + fixed(floor(a*10**10)) + ", " +
          fixed(ceil(b*10**10)) + "]")


H = Q(1, 2)
tau = Q(19,41)
c = 1 - 2*tau
s = 5*c
eta = Q(1, 10**6)
buf = Q(1, 10**6)
M6, M8, M10, M12 = 5*tau/13, 5*tau/18, 15*tau/68, 2*tau/11


def hux(w):
    check(Q(1, 6) <= w <= H, 'Huxley domain')
    return 4*tau*w/(1+2*w)


def gm(w):
    check(Q(1, 3) <= w < H, 'GM domain')
    return tau*max(10*w/(3+4*w), (10*w-5*H)/(8*w-3*H))


def geometry():
    check(1-tau == Q(22,41) < Q(537,1000) < Q(13, 24) < Q(41, 75) < Q(5, 9),
          'exponent order')
    check(Q(13,24)-(1-tau)==Q(5,984) and Q(41,75)-(1-tau)==Q(31,3075),
          'reported differences')
    check(1-tau > Q(53, 100) > Q(19, 36), 'scope')
    check(2*tau+8*eta < 1 and c > 20*eta, 'logarithmic case')
    check(tau+c == 1-tau and c+ hux(Q(5, 12)) < H, 'upper split')
    check(hux(Q(3, 7)) < Q(3, 7) and 4*tau < 1+2*Q(3, 7),
          'increasing denominator in the Huxley ratio')
    check(H-Q(1, 14) == Q(3, 7) and 6*Q(1, 14) == Q(3, 7)
          and 6*Q(1, 12) == H, 'sixth power')
    for k, m in [(6,M6), (8,M8), (10,M10), (12,M12)]:
        j = k//2-1
        w = Q(j,k)
        check(gm(w)/j == m and hux(w)/j >= m, 'length cap')
        check(1-(k-1)*m > 5*eta, 'free atoms')
    # A strict crossing. B is total loss, T = tau-B. Test the affine
    # contradictions for B <= B0 at both endpoints of that interval.
    B0, B1 = tau-3*c, tau-2*c
    check(B0==Q(10,41) and B1==Q(13,41), 'B window')
    for B in (Q(0), B0):
        T = tau-B
        check(5*T/6+c>B, 'cube Huxley contradiction')
        check(B-T/2-c <= B/4, 'strict fourth moment makes square available')
        check(11*T/16+c+B/12 > B, 'square first GM branch')
        check(T/2+2*c >= B-Q(2,41), 'both side branches first')
        check((3*T/2+c+5*B)/8 >= B-Q(2,41), 'both side branches second')
        check(2*c-T/8+5*B/16 >= B-Q(2,41), 'mixed side branches')
        check((T+c+B/4)/7>Q(2,41), 'square second GM branch')
    for B in (B0, B1):
        T = tau-B
        for d in (T/2+c,T):
            for b in (2*d-5*T/4, d/8+5*B/16):
                check(26*b>=9*B and d+2*b>=s, 'two strict sides')
        check(c+B/3>Q('.154'), 'free pivot')
        check(17*tau/8+B/24<1 and 3*tau/2+2*B/3<1,
              'unequal remainder at five pivots')
    check((tau-B0)/6 == c/2, 'sixth power when T < 3c')
    check(H-Q(9,26)==Q(2,13)<Q(1,6) and 2*Q(2,13)<Q(1,3),
          'opposite unequal shares')
    # If u=m*v with v>=1/12, m>=2 and (m-1)v<=2/13 then m=2.
    check(2*Q(1,12)>Q(2,13), 'multiple of a small share')
    check([l for l in range(1,7) if Q(1,12)<=Q(1,2*l)<=Q(2,13)]
          == [4,5,6], 'possible denominators')
    check(3*H+Q(2,3) < 2+Q(1,3), 'three quarter shares')
    check(4*Q(1,6)+4*Q(1,12)==1, 'four pivot tie')
    check(hux(Q(6,13))/3 < tau/4+c/2 and 2*(1-2*s)-tau == c,
          'four pivots and two exceptions, twisted bound')
    check(2*Q(1,4)+Q(2,13)<1,
          'twist loss condition at four pivots')
    # For l=4 only k=1 needs the twist. In the positive-penalty
    # branch E >= 7*T/26+2*c/13, E <= T/3, hence T >= 12*c/5.
    check(1+Q(4,3)==2+Q(1,3), 'two quarter shares')
    check(H+Q(11,8)<2 and Q(2,13)/(Q(1,3)-Q(7,26))==Q(12,5),
          'eights, no penalty or T lower bound')
    for T in (12*c/5,3*c):
        B = tau-T
        check(max(5*T/24+B/16,B/6)<7*T/26+2*c/13, 'eights, GM')
    # For l=5 we may twist with no penalty. E <= T/4.
    check(M10 < tau/4, 'tenths small enough')
    for k in (2,3):
        check(k*H+(10-2*k-k*H)/4 < 2+Q(1,3), 'tenths k >= 2')
    check(Q(2,15)/(Q(1,4)-Q(1,5)) == Q(8,3), 'tenths T lower bound')
    for T in (8*c/3,3*c):
        B=tau-T
        check(max(5*T/32+B/20,7*B/40)<T/5+2*c/15, 'tenths, GM')
    print('Threshold theta >',1-tau,'with strict height below',tau)
    print('Height, strict crossings, exact half partitions and twists passed.')


# Each row gives a shape, the caps at which cancellation is required,
# and the nonnegative multiplier in C_r. One unit of the outer
# enlargement is buf for each unit in that cap (max two per slot).
def shape(p, caps, coef):
    return (p, tuple(caps[i][0] for i in p),
            tuple(caps[i][0]+buf*caps[i][1] for i in p), coef)


def patterns():
    units = {'1':(M12,1), '2':(M6,1), '3':(M6+M12,2), '4':(2*M6,2)}
    out = [shape('22224', units, Q(1,3))]
    for k,m in [(8,M8),(10,M10)]:
        out.append(shape('a'*(k-2)+'b', {'a':(m,1),'b':(2*m,2)}, Q(2,k)*(Q(15,16) if k==10 else 1)))
    for p,coef in [('1122222',Q(7,9)),('1112223',Q(23,240)),
                   ('11111223',Q(55,1512)),('1111111122',Q(83,3888)),
                   ('11111111112',Q(1,32)),('111111111111',Q(1,32))]:
        out.append(shape(p, units, coef))
    return out


@lru_cache(None)
def cycles(p):
    """Count permutations by the sorted sums on their labelled cycles."""
    if not p:
        return {():1}
    out=Counter()
    classes=tuple(Counter(p[1:]).items())
    for js in product(*(range(n+1) for i,n in classes)):
        block=p[0]+sum(i*j for (i,n),j in zip(classes,js))
        mult=fac(sum(js))*prod(comb(n,j) for (i,n),j in zip(classes,js))
        rest=tuple(i for (i,n),j in zip(classes,js) for _ in range(n-j))
        for q,count in cycles(rest).items():
            out[tuple(sorted((block,)+q))]+=mult*count
    check(sum(out.values())==fac(len(p)), 'cycle counts')
    return out


def caps_for_blocks(p, source):
    """Bounds for any group of the indicated integer label sum.

    On the mixed 12-unit family, each 1 costs at most M12 and a
    2 costs at most M6. In particular two 1s fit under the 2-cap.
    """
    if source==12:
        return tuple((j//2)*M6+(j%2)*M12 for j in p)
    m={6:M6,8:M8,10:M10}[source]
    return tuple(j*m for j in p)


def response(p,source):
    total=Q(0)
    pieces=Counter()
    for q,mult in cycles(p).items():
        r=len(q)
        if r<5:
            continue
        hi=caps_for_blocks(q,source)
        lo=tuple(1-caps_for_blocks((source-j,),source)[0] for j in q)
        if r==5 and hi[0]+hi[1]>=s-buf:
            check(source==10 and q==(2,)*5 and 1-6*M10>=s, 'five-pair plateau')
            term=Q(fac(4)*mult,fac(len(p)-1))
            total+=term
            pieces['F']+=term
        for name,base,outer,coef in patterns():
            if len(name)!=r:
                continue
            # The block lengths need not be ordered as the labels.
            # Order statistics are monotone in each coordinate.
            if all(x<=y for x,y in zip(sorted(hi),base)):
                term=Q((-1)**(r-1)*fac(r-1)*mult,fac(len(p)-1))*coef
                total+=term
                pieces[name]+=term
            else:
                check(any(x>y for x,y in zip(sorted(lo),outer))
                      or sum(min(x,y) for x,y in zip(sorted(hi),outer))<1,
                      ('transition not resolved',p,q,name))
    check(total==1, ('uncancelled',p,total))
    print('source',source, ''.join(map(str,p)), 'ratio',str(total),
          'terms', ', '.join(k+'='+str(v) for k,v in sorted(pieces.items())))


def cancellation():
    check(2*M12<=M6 and 1-6*M6+M6/2>5*eta, 'mixed shares are free')
    Y=1-5*s/2
    check(Y==Q(7,82) and Y<s-buf and 1-2*(s-buf)<s, 'total remainder')
    for name,base,outer,coef in patterns():
        check(sum(outer)-1+eta<min(outer) and list(outer)==sorted(outer),
              'shape support')
        if len(name)==5:
            check(max(outer)<s, 'a merged pair exceeds the fifth cap')
        else:
            check(1-sum(outer[2:])>Y, 'two extra-only blocks cannot occur')
    for k in (6,8,10):
        response((1,)*k,k)
    for k in range(7):
        response((1,)*(12-2*k)+(2,)*k,12)
    for j in range(32):
        check(fac(j)*comb(j+4,4)*fac(4)==fac(j+4), 'insertion count')


def lower():
    # Condition on the minimum m. The other variables are at least
    # max(m,s0-m), giving a simplex of side R. Its product bound
    # is minimized at one of three endpoints by log concavity.
    s0=s-buf
    m0=(4*s0-1)/3
    D=1-5*s0/2
    check(0<m0<s0/2<Q(1,5), 'minimum interval')
    P=min(m0*((1-m0)/4)**4, (s0/2)**4*(1-2*s0), Q(1,5)**5)
    loss=D**4/(45*P)
    show('five-pair loss',0,loss)
    for name,base,outer,coef in patterns():
        d=sum(outer)-1
        r=len(name)
        check(0<d<min(outer), 'slack')
        p=prod(outer)*(1-d/min(outer))
        mult=fac(r)//prod(fac(k) for k in Counter(outer).values())
        term=coef*mult*d**(r-1)/(r*fac(r-1)*p)
        show('loss '+name,0,term)
        loss+=term
    show('alpha minus',1-loss,1)
    return 1-loss


NUM = (
    1000000, -1000000, 1000000, -1000000, 1000000, 456433, 30000000, -1000000, 1000000,
    -1000000, 1000000, 95807, 1000000, -1000000, 1000000, 460856, -1000000, 1000000,
    -540007, 1000000, -556902, 0, -1000000, 1000000, -1000000, 1000000, -65241,
    1000000, -1000000, 1000000, -179066, -1000000, 1000000, -987706, 1034310, -168469,
    1000000, -1000000, 1000000, -858015, -1000000, 1230333, -530866, 1465404, -631356,
    -801457, 1088423, -272694, 1116696, 2936249, -1000000, 1000000, -1000000, 1000000,
    -435052, 1000000, -1000000, 1000000, -1000000, -1000000, 1075654, -848417, 1073939,
    -256737, 1000000, -1000000, 1023010, -845116, -1000000, 1228706, -753403, 1212721,
    -1000000, 1304630, -375728, 1319895, 1259047, 1000000, -1000000, 1133122, -567300,
    -1000000, 1293253, -525741, 1294729, -737586, 1195037, 1087874, 940784, -1000000,
    1418906, 1428636, 2731280, 1507959, -1000000, 1000000, -1000000, 1000000, -532361,
    1000000, -1000000, 1000000, -1000000, -1000000, 1219359, -781963, 1299013, 1000000,
    -1000000, 1133209, -1073332, -1000000, 1339377, -799625, 1380687, -731253, 1130544,
    1227299, 1913006, 1000000, -1000000, 1155429, -933731, -1000000, 1371323, 1356124,
    -1000000, 1476611, 1435673, 1199127, -1000000, 1333863, 1409817, 1070921, 1319733,
    1000000, -1000000, 1480820, -1384540, -1000000, 1590392, 1641416, -1000000, 1596690,
    1621976, 2293436, -1000000, 1598145, 1752874, 1336628, 1802511, -1000000, 1867713,
    1674934, 2091227, 2290196, 3300029, -1000000, 1000000, -1000000, 1000000, -1000000,
    1000000, -1000000, 1020277, -976185, -1000000, 1324691, -802288, 1380746, 1000000,
    -1000000, 1163779, -974661, -1000000, 1383653, 1509791, -1000000, 1475221, 1575674,
    1379690, 1000000, -1000000, 1310633, -1027759, -1000000, 1577617, 1566061, -1000000,
    1701903, 1596080, 1562883, -1000000, 1571460, 1651003, 1242447, 1558436, 1000000,
    -1000000, 1282358, -1000000, 1381195, 1496858, -1000000, 1271150, 1448071, 1027414,
    -1000000, 1484730, 1540668, 1378684, 1247046, -666666, 1079787, 1068313, 1131085,
    960441, 1000000, -1000000, 1316576, -1000000, 1432734, 1556680, -1000000, 1388534,
    1438234, 1368540, -991689, 1550216, 1475589, 1603160, 1634037, 36760, 304461,
    480260, 376846, 243389, 146329, 319109, -1000000, 1000000, -1000000, 1000000,
    -1000000, 1000000, -1000000, 1060075, -1014934, -1000000, 1339119, 1482422, 1000000,
    -1000000, 1420506, -1362976, -1000000, 1519180, 1721263, -998170, 1634195, 1972155,
    1924592, 1000000, -1000000, 1426151, -1000000, 1351342, 1372379, -1000000, 1432323,
    1472790, 1585450, -1000000, 1368372, 1432355, 1601370, 1811140, 1000000, -1000000,
    1451001, -1000000, 1471551, 1497454, -1000000, 1424259, 1519890, 1907912, -1000000,
    1397880, 1273137, 1437066, 1420361, 0, 467354, 499853, 547997, 1000000,
    -1000000, 1336177, -1000000, 1297644, 1406009, -1000000, 1349592, 1466715, 1401962,
    -500000, 759885, 714300, 755713, 0, 456132, 163645, 29982, 363471,
    1000000, -1000000, 1453759, -1000000, 1343633, 1374177, -601888, 1006840, 1048410,
    1048799, -398111, 808145, 627259, 147199, 267196, 98742, 513219, 333334,
    -1000000, 1000000, -1000000, 1000000, -856511, 1000000, -1000000, 1143158, -1143157,
    -1000000, 1443795, 1616219, 1000000, -1000000, 1476577, -1000000, 1468262, 1468582,
    -1000000, 1840448, 1441908, 2113020, 1000000, -1000000, 1565940, -1000000, 1504866,
    1642876, -1000000, 1685846, 1398204, 1251047, -1000000, 1628250, 1387431, 1658848,
    2205454, 1000000, -1000000, 1319063, -1000000, 1313650, 1433596, -1000000, 1354728,
    1359694, 1170050, -500000, 822594, 882895, 836443, 0, 405110, 277405,
    1000000, -1000000, 1382462, -1000000, 1342549, 1474219, -981844, 1437967, 1275430,
    1445199, -18155, 344680, 292542, 10749, 374412, 0, 337741, 1000000,
    -1000000, 1291302, -1000000, 1418906, 1398581, -500914, 879562, 692996, 0,
    412818, 0, 307861, 148969, 148139, 1000000, -1000000, 1450602, -1000000,
    1509187, 1454216, 41042, 249034, 54025, 268513, 68585, 132182, 184263,
    154592, -1000000, 1000000, -1000000, 1045644, -1182572, 1000000, -1000000, 1182795,
    -1000000, 1738943, 1949313, 1000000, -1000000, 1122861, -1000000, 1483650, 1592668,
    -1000000, 1251100, 1371833, 1516236, 1000000, -1000000, 1224951, -1000000, 1551780,
    1521811, -1000000, 1475004, 1262275, 1390164, -262413, 678382, 540471, 1000000,
    -1000000, 1287916, -1000000, 1268460, 1338637, -634373, 928319, 837324, 0,
    321282, 0, 203526, 1000000, -1000000, 1354300, -952227, 1164093, 1168773,
    -47772, 294342, -47772, 335699, 0, 0, 1000000, -781159, 1001552,
    -435602, 541407, -500914, 422134, -218840, -218840, -218840, -283085, 1000000,
    -633729, 858461, -456968, 504510, -329225, -335433, -250806, -228172, -225886,
    -158119, 1000000, -417276, 834553, -403141, -246925, -245330, -237402, -162450,
    -67437, -149910, -145912, -666666, 666667, -666666, 1252863, 666667, -666666,
    1052569, -666666, 855286, 973904, 666667, -666666, 922991, -666666, 770067,
    864804, -510625, 568490, 518155, 666667, -666666, 975108, -580598, 633240,
    606051, -86068, 155344, -172136, 258176, 666667, -481550, 469310, -322303,
    263923, -344363, 329074, -185116, -352203, 666667, -389347, 306227, -319111,
    181401, -237674, -270935, -295876, -292138, 666667, -307762, 221382, -253524,
    -309682, -245862, -343348, -286276, -313488, 666667, -348062, 192936, -253735,
    -286469, -242704, -262266, -287473, -271415, -199979, 666667, -294975, -333333,
    -244198, -254380, -195864, -142289, -48398, -54131, 333334, -147302, -125015,
    -44930, -30997, 59166, -3544, -666666, 666667, -666666, 1000000, 666667,
    -666666, 893459, -666666, 733883, 926062, 666667, -616698, 774729, -320123,
    384868, -445914, 442943, 666667, -477494, 413739, -333333, 221875, -239140,
    -294728, 666667, -333900, 124438, -309669, -353106, -333937, -408340, 666667,
    -327848, 75295, -333333, -357633, -374156, -258326, -263748, 666667, -310099,
    -333333, -363913, -268159, -327812, -257313, -288213, 666667, -333333, -333333,
    -302051, -323745, -264185, -266108, -222154, -210086, 666667, -333333, -333333,
    -293784, -294286, -169700, -144139, 333334, -166666, -111628, -85341, -74269,
    333334, -101389, -6292, -666666, 666667, -504599, 791252, 666667, -447200,
    618374, -333333, 248545, 666667, -333986, 185195, -343411, -428334, 666667,
    -380503, 209040, -357979, -365623, -369085, 666667, -367077, -433004, -411674,
    -364705, -374432, 666667, -394051, -451546, -388296, -394705, -255499, -235770,
    666667, -414366, -392782, -427712, -262782, -316687, -181377, -187630, 666667,
    -414366, -404398, -327239, -314214, -201910, -172401, 666667, -414366, -405816,
    -259172, -261997, 333334, -194920, -113442, 333334, -121057, 333334, -666666,
    666667, -206207, 257942, 666667, -313049, 242788, -288245, 666667, -332229,
    -376713, -395032, 666667, -380868, -390220, -390607, -403440, 666667, -408840,
    -448086, -409071, -369803, -386624, 666667, -441189, -484578, -410732, -411853,
    -261519, -218447, 666667, -485057, -449141, -470065, -324000, -273532, 666667,
    -546440, -460758, -332418, -327762, 666667, -483987, -394544, 333334, -254494,
    333334, 333334, 333334, -666666, 666667, 0, 0, 666667, -245406,
    -286314, 666667, -321041, -349078, -380235, 666667, -445808, -404998, -418251,
    -346231, 666667, -477290, -469593, -433350, -309229, -322686, 666667, -505241,
    -499365, -438358, -354653, 666667, -526474, -516311, -467942, 666667, -564416,
    -523509, 666667, -666666, 333334, 333334, 333334, 333334, 333334,
)
# Bin endpoints scaled by 4920. NUM is in reverse-coordinate
# lexicographic order, divided by 10^6.
BINS = (360,410,492,533,574,615,656,697,738,820,902,984,1066,1148,1230)
DEN = 10**6


def vectors(bounds,limit):
    if not bounds:
        yield ()
        return
    for j in range(limit//bounds[-1]+1):
        for p in vectors(bounds[:-1],limit-j*bounds[-1]):
            yield p+(j,)


def sign_table():
    check(Q(BINS[0],4920)==c and all(x<y for x,y in zip(BINS,BINS[1:])),
          'bin endpoints')
    keys=list(vectors(BINS[1:],2460))
    check(len(keys)==len(NUM)==827 and NUM[0]==DEN, 'table size and unit')
    check(keys==sorted(keys,key=lambda v:v[::-1]), 'table order')
    # For each possible marking count evaluate its entire binomial transform.
    # Encode counts as base-16 digits to make the inner loop small.
    check(4920 < 16*min(BINS), 'one digit per bin')
    def label(v):
        return sum(n<<(4*i) for i,n in enumerate(v))
    table={label(v):w for v,w in zip(keys,NUM)}
    check(len(table)==len(keys), 'encoding')
    minimum=DEN
    count=0
    for v in vectors(BINS[:-1],4919):
        terms=[(0,1)]
        for i,n in enumerate(v):
            if n:
                terms=[(a+(j<<(4*i)),b*comb(n,j))
                       for a,b in terms for j in range(n+1)]
        value=sum(t*table.get(j,0) for j,t in terms)
        check(value>=0, ('upper sign',v,value))
        minimum=min(minimum,value)
        count+=1
    check(count==127154, 'count vectors')
    print('Signed divisor coefficients', len(keys), 'count vectors',count,
          'minimum scaled weight',minimum)
    return keys


def log_bounds(a,b):
    x=Q(b-a,b+a)
    check(0<x<Q(1,3), 'log series')
    j=20
    lo=sum(2*x**(2*i+1)/(2*i+1) for i in range(j))
    hi=lo+2*x**(2*j+1)/((2*j+1)*(1-x*x))
    scale=10**24
    return Q(floor(lo*scale),scale), Q(ceil(hi*scale),scale)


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

def upper(keys):
    l,h=omega_window(H/c,1/c,8192)
    show('Buchstab on the full interval',l,h)
    logs=[log_bounds(a,b) for a,b in zip(BINS,BINS[1:])]
    a=b=Q(0)
    for key,number in zip(keys,NUM):
        check(sum(x*y for x,y in zip(key,BINS[1:]))<=2460,'marked mass')
        factor=Q(number,DEN*prod(fac(j) for j in key))/c
        x=factor*l*prod(I[0]**j for I,j in zip(logs,key))
        y=factor*h*prod(I[1]**j for I,j in zip(logs,key))
        a+=min(x,y)
        b+=max(x,y)
    show('alpha plus',a,b)
    return a,b


def endpoint_six():
    # A formal failure of strict saving at t0. Each pair gives
    # (length exponent, loss exponent).
    P=(Q(15,82),Q(9,164))
    S=(Q(11,82),Q(8,164))
    atoms=[P]*4+[S]*2
    B=sum(b for a,b in atoms)
    T=tau-B
    check(sum(a for a,b in atoms)==1 and B==Q(13,41), 'endpoint totals')
    check(all(2*(a-2*b)<=T for a,b in atoms), 'endpoint fourth moments')
    cases=0
    for i in range(1+floor(B/(2*P[1]))):
        for j in range(1+floor(B/(2*S[1]))):
            a,b=(i*P[z]+j*S[z] for z in range(2))
            if b==0 or 2*b>=B:
                continue
            d=a-2*b
            check(d<=T and d<=T/2+b and
                  d<=max(5*T/8+b/2,8*b-5*B/2), ('endpoint power',i,j))
            cases+=1
    check(cases==7,'all powers below half')
    for a,b in (P,S):
        for x,y in (P,S):
            check(2*b+y<B and 2*(a-2*b)+(x-2*y)<=T+max(0,2*x-tau/2),
                  'endpoint twists')
    check(2*(P[0]-2*P[1])+S[0]-2*S[1]==T+2*S[0]-tau/2,
          'endpoint Watt equality')
    check(all(len(name)!=6 for name,base,outer,num in patterns()),
          'no direct six-slot term')
    count=0
    for i,j in combinations(range(6),2):
        v=sorted([a for k,(a,b) in enumerate(atoms) if k not in (i,j)]
                 +[atoms[i][0]+atoms[j][0]])
        for name,base,outer,num in patterns():
            if len(name)==5:
                check(any(x>y for x,y in zip(v,outer)), 'endpoint inactive row')
        check(sum(v[:2])>=s or sum(v[:2])<s-buf,'endpoint F transition')
        count+=int(sum(v[:2])>=s)
    check(count==1 and Q(count*fac(4),fac(5))==Q(1,5),'endpoint ratio')
    print('Endpoint six-factor witness: 7 power tests, 4 twists, ratio 1/5.')


def diagnostics():
    endpoint_six()
    # Feasibility of the old five-factor boundary, and of seven
    # equal factors at the new diagnostic height 13/28.
    for k,t,B in [(5,Q(34,75),Q(4,15)),(7,Q(13,28),Q(1,4))]:
        T=t-B
        check(2*(1-2*B)/k<=T, 'centred fourth moment')
        for j in range(1,(k+1)//2):
            a=Q(j,k)
            b=B*a
            d=a-2*b
            check(d<=T and d<=T/2+b and
                  d<=max(5*T/8+b/2,8*b-5*B/2), 'power test')
        if k==7:
            D=(1-2*B)/k
            check(3*D==T and 2*D<=T and Q(1,k)>t/4,'seven-factor equality')
            for j in range(1,k-2):
                check(2*D+j*D<=T+max(0,2*Q(j,k)-t/2),'twisted test')
            for q in cycles((1,)*k):
                v=[Q(n,k) for n in q]
                if len(q)==5:
                    check(sum(v[:2])<s-buf,'seven-factor F inactive')
                for name,base,outer,num in patterns():
                    if len(q)==len(name):
                        check(any(x>y for x,y in zip(v,outer)),
                              'seven-factor row inactive')
        else:
            b2=Q(2,5)*B
            check(4*B/5+t-Q(2,5)==B and
                  8*b2-5*B/2==T and 5*T/8+b2/2==Q(17,100)<T,
                  'five-factor equality')
    check(Q(30,13)*tau-1==Q(37,533), 'scalar density excess')


if __name__=='__main__':
    geometry()
    cancellation()
    L=lower()
    U0,U1=upper(sign_table())
    show('3 alpha minus - alpha plus',3*L-U1,3-U0)
    show('relative density',L/U1,1/U0)
    check(L>Q('.99409') and U1<Q('2.97720') and U0>0, 'sufficient masses')
    check(3*L-U1>Q('.00508139') and L/U1>Q('.33390225')>Q(1,3),
          'local density margin')
    diagnostics()
    print('PASS: finite inequalities, cancellation, signs and integral bounds only.')
