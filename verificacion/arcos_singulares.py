"""
Verificación de la proposición sobre ausencia de arcos singulares.

Modelo (2.1), funcional a*int N + b*N(T), H = a N + <p, F(x, u)>, u = mu_S,
función de conmutación phi = -p_S S (convención del manuscrito, H se maximiza).

Se verifica:
  1. (a > 0) Sobre la variedad singular {Psi0 = ... = Psi3 = 0}, el coeficiente de u en la
     cuarta derivada es 2 a kS pi S^2 / R (identidad beta4 = 2 a kS pi S^2/R - Psi3, sin
     suponer ningún determinante no nulo).
  2. (a > 0) Con series de Taylor exactas del flujo hamiltoniano: phi, phi', phi'', phi'''
     se anulan idénticamente en u y phi'''' es afín en u con ese coeficiente.
  3. (a = 0) Identidad dB/dt = (sigma+mu_A-mu_J)[gamma kJ J (2 p_A - p_J) - B] sobre {p_R = p_S = 0}.
  4. (a = 0) En la variedad especial {gamma kJ J = 2 beta kA A, R = Rbar}: arco de orden 3,
     coeficiente -4 beta kA kS^2 Rbar (sigma+mu_A-mu_J)^2 A S^2 p_A y control singular
     (A/S) Theta / (gamma kS (4 beta kA + gamma kJ)).
  5. Valor de Theta para los parámetros de la Tabla 1.
  6. (a = 0) Sobre la variedad especial: J, A ~ exp(lambda t) con lambda < 0, valor del
     Hamiltoniano h y cota Rbar < R*/2.
Requiere sympy. Tiempo de ejecución: unos segundos.
"""
import random
from fractions import Fraction as Fr
from math import factorial
import sympy as sp

R, J, A, S, pR, pJ, pA, pS, u = sp.symbols('R J A S p_R p_J p_A p_S u')
pi, kJ, kA, kS, be, ga, mJ, mA, si, a = sp.symbols(
    'pi kappa_J kappa_A kappa_S beta gamma mu_J mu_A sigma a', positive=True)
X, P = [R, J, A, S], [pR, pJ, pA, pS]
F = [pi - (kJ*J + kA*A + kS*S)*R, (be*kA*A - ga*kJ*J)*R - mJ*J,
     ga*kJ*J*R - (si + mA)*A, si*A - u*S]
H = a*(J + A + S) + sum(q*f for q, f in zip(P, F))
Pdot = [-sp.diff(H, x) for x in X]

def D(e):
    """Derivada a lo largo del flujo hamiltoniano con u congelado."""
    return sp.expand(sum(sp.diff(e, x)*f for x, f in zip(X, F)) +
                     sum(sp.diff(e, q)*g for q, g in zip(P, Pdot)))

def ok(flag):
    return "OK" if flag else "FALLA"

# ---------- 1. Caso a > 0: identidad simbólica ----------
Psi = [sp.expand(-pS*S)]
for _ in range(3):
    Psi.append(sp.expand(D(Psi[-1]).subs(u, 0)))        # partes libres de u
M = {pS: 0, pR: a/(kS*R)}
b4 = sp.expand(-S*sp.diff(Psi[3], S) + pS*sp.diff(Psi[3], pS)).subs(M)
E2 = sp.numer(sp.together(Psi[2].subs(M)))
pA_sol = sp.solve(E2, pA)[0]                             # coef. de p_A en Psi2|M = J R^2 S gamma kJ kS != 0
diff = sp.together(b4.subs(pA, pA_sol) - 2*a*kS*pi*S**2/R)
E3 = sp.together(Psi[3].subs(M).subs(pA, pA_sol))
print("1. beta4 - 2 a kS pi S^2/R = -Psi3 sobre M:", ok(sp.simplify(diff/E3) == -1))

# ---------- utilidades: derivadas exactas por series de Taylor ----------
def _mul(x, y, n):
    return sum(x[i]*y[n - i] for i in range(n + 1))

def derivs(z0, prm, aa, uu, K):
    pi_, kJ_, kA_, kS_, be_, ga_, mJ_, mA_, si_ = prm
    Z = [[Fr(v)] for v in z0]
    for n in range(K):
        Rr, Jj, Aa, Ss, qR, qJ, qA, qS = Z
        c = [kJ_*Jj[i] + kA_*Aa[i] + kS_*Ss[i] for i in range(n + 1)]
        m = [be_*kA_*Aa[i] - ga_*kJ_*Jj[i] for i in range(n + 1)]
        d0 = 1 if n == 0 else 0
        Fn = [pi_*d0 - _mul(c, Rr, n),
              _mul(m, Rr, n) - mJ_*Jj[n],
              ga_*kJ_*_mul(Jj, Rr, n) - (si_ + mA_)*Aa[n],
              si_*Aa[n] - uu*Ss[n],
              _mul(qR, c, n) - _mul(qJ, m, n) - ga_*kJ_*_mul(qA, Jj, n),
              -aa*d0 + kJ_*_mul(qR, Rr, n) + ga_*kJ_*_mul(qJ, Rr, n) + mJ_*qJ[n] - ga_*kJ_*_mul(qA, Rr, n),
              -aa*d0 + kA_*_mul(qR, Rr, n) - be_*kA_*_mul(qJ, Rr, n) + (si_ + mA_)*qA[n] - si_*qS[n],
              -aa*d0 + kS_*_mul(qR, Rr, n) + uu*qS[n]]
        for i in range(8):
            Z[i].append(Fn[i]/(n + 1))
    phi = [-_mul(Z[7], Z[3], n) for n in range(K + 1)]
    return [phi[n]*factorial(n) for n in range(K + 1)]

def as_poly_in_u(z0, prm, aa, K):
    us = list(range(K + 2))
    vals = [derivs(z0, prm, aa, Fr(v), K) for v in us]
    U = sp.Symbol('u')
    return [sp.Poly(sp.interpolate([(us[j], sp.Rational(vals[j][k].numerator, vals[j][k].denominator))
                                    for j in range(len(us))], U), U) for k in range(K + 1)]

def rnd():
    return Fr(random.randint(3, 40), 10)

random.seed(2026)

# ---------- 2. Caso a > 0: chequeo exacto en puntos al azar de M ----------
good = True
for _ in range(5):
    prm = [rnd() for _ in range(9)]
    st = [rnd() for _ in range(4)]
    aa = rnd()
    vals = dict(zip([pi, kJ, kA, kS, be, ga, mJ, mA, si], [sp.Rational(v.numerator, v.denominator) for v in prm]))
    vals.update(dict(zip([R, J, A, S], [sp.Rational(v.numerator, v.denominator) for v in st])))
    vals[a] = sp.Rational(aa.numerator, aa.denominator)
    sol = sp.solve([sp.numer(sp.together(Psi[k].subs(M).subs(vals))) for k in (2, 3)], [pJ, pA], dict=True)[0]
    qR = vals[a]/(vals[kS]*vals[R])
    z0 = st + [Fr(int(sp.numer(qR)), int(sp.denom(qR))),
               Fr(int(sp.numer(sol[pJ])), int(sp.denom(sol[pJ]))),
               Fr(int(sp.numer(sol[pA])), int(sp.denom(sol[pA]))), Fr(0)]
    polys = as_poly_in_u(z0, prm, aa, 4)
    low_zero = all(p.is_zero for p in polys[:4])
    c4 = polys[4].all_coeffs()
    pred = 2*aa*prm[3]*prm[0]*st[3]**2/st[0]
    good &= low_zero and polys[4].degree() == 1 and c4[0] == sp.Rational(pred.numerator, pred.denominator)
print("2. a>0: phi..phi''' = 0 y d(phi'''')/du = 2 a kS pi S^2/R en 5 puntos al azar:", ok(good))

# ---------- 3. Caso a = 0: identidad para dB/dt ----------
m_ = be*kA*A - ga*kJ*J
B = pJ*m_ + pA*ga*kJ*J
Bdot = sp.expand(D(B).subs({a: 0, pR: 0, pS: 0}))
print("3. dB/dt = (sigma+mu_A-mu_J)[gamma kJ J (2 p_A - p_J) - B] sobre p_R=p_S=0:",
      ok(sp.expand(Bdot - (si + mA - mJ)*(ga*kJ*J*(2*pA - pJ) - B)) == 0))

# ---------- 4. Caso a = 0: variedad especial, orden 3 ----------
good = True
n = 0
while n < 5:
    prm = [rnd() for _ in range(9)]
    pi_, kJ_, kA_, kS_, be_, ga_, mJ_, mA_, si_ = prm
    if si_ + mA_ <= mJ_:
        continue
    k = 2*be_*kA_/(ga_*kJ_)
    Rb = 2*(si_ + mA_ - mJ_)/(4*be_*kA_ + ga_*kJ_)
    Av = Fr(1, 20)
    Sv = (pi_/Rb - (kJ_*k + kA_)*Av)/kS_
    if Sv <= 0:
        continue
    n += 1
    for qA in (Fr(1), Fr(-3, 2)):
        polys = as_poly_in_u([Rb, k*Av, Av, Sv, 0, 2*qA, qA, 0], prm, 0, 6)
        low_zero = all(p.is_zero for p in polys[:6])
        c6 = polys[6].all_coeffs()
        beta6 = -4*be_*kA_*kS_**2*Rb*(si_ + mA_ - mJ_)**2*Av*Sv**2*qA
        Theta = si_*ga_*kS_*(4*be_*kA_ + ga_*kJ_) - kA_*(2*be_ + ga_)*(4*be_*kA_*mJ_ + ga_*kJ_*(si_ + mA_))
        using = (Av/Sv)*Theta/(ga_*kS_*(4*be_*kA_ + ga_*kJ_))
        root = -c6[1]/c6[0]
        good &= (low_zero and polys[6].degree() == 1
                 and c6[0] == sp.Rational(beta6.numerator, beta6.denominator)
                 and root == sp.Rational(using.numerator, using.denominator))
print("4. a=0: phi..phi^(5) = 0, coeficiente de u en phi^(6) y control singular en 5 casos al azar:", ok(good))

# ---------- 5. Tabla 1 ----------
pi_, kJ_, kA_, kS_, be_, ga_, mJ_, mA_, si_ = 10, 1, 2.5, 2, 1, 1, 1, 0.5, 1
Theta = si_*ga_*kS_*(4*be_*kA_ + ga_*kJ_) - kA_*(2*be_ + ga_)*(4*be_*kA_*mJ_ + ga_*kJ_*(si_ + mA_))
print(f"5. Tabla 1: sigma+mu_A-mu_J = {si_ + mA_ - mJ_}, Theta = {Theta} (< 0: el control singular con a=0 sería negativo)")

# ---------- 6. Caso a = 0: Hamiltoniano sobre la variedad especial y Rbar < R*/2 ----------
good = True
n = 0
while n < 20:
    prm = [rnd() for _ in range(9)]
    pi_, kJ_, kA_, kS_, be_, ga_, mJ_, mA_, si_ = prm
    if si_ + mA_ <= mJ_:
        continue
    n += 1
    k = 2*be_*kA_/(ga_*kJ_)
    Rb = 2*(si_ + mA_ - mJ_)/(4*be_*kA_ + ga_*kJ_)
    lam = 2*be_*kA_*Rb - si_ - mA_
    Av, qA = Fr(1, 7), Fr(-2, 3)
    Jv = k*Av
    Jd = (be_*kA_*Av - ga_*kJ_*Jv)*Rb - mJ_*Jv
    Ad = ga_*kJ_*Jv*Rb - (si_ + mA_)*Av
    Hval = 2*qA*Jd + qA*Ad                                  # a = 0, p_R = p_S = 0, p_J = 2 p_A
    good &= (lam < 0 and Hval == lam*qA*Av*(4*be_*kA_ + ga_*kJ_)/(ga_*kJ_)
             and Jd == lam*Jv and Ad == lam*Av)
    s = float(si_ + mA_)
    Rstar = (s + (s**2 + 4*float(be_*kA_)*s*float(mJ_)/float(ga_*kJ_))**0.5)/(2*float(be_*kA_))
    good &= float(Rb) < Rstar/2
print("6. a=0: J, A ~ exp(lambda t) con lambda < 0, valor de h y Rbar < R*/2 en 20 casos al azar:", ok(good))
