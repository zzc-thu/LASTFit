"""Algebra checks for text only; no solver or CFD validation is performed."""
import sys, json, math
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0, r'F:\article\博士\cpc\cpc_v3_work_materials_20261011\figure_revision\python_packages')
import numpy as np

root = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(20261125)
gamma, K = 1.4, .4
worst_jac = worst_eigen = worst_inverse = 0.
for _ in range(32):
    rho, p = np.exp(rng.uniform(-1.5, 1.5, 2))
    v, g = rng.normal(size=3), rng.normal(size=3)
    xt = rng.normal()
    e = p/K + .5*rho*np.dot(v,v)
    U = np.r_[rho, rho*v, e]
    q2, w, H = v@v, v@g, (e+p)/rho
    A = np.zeros((5,5))
    A[0,1:4] = g
    A[1:4,0] = .5*K*q2*g-w*v
    A[1:4,1:4] = w*np.eye(3)+np.outer(v,g)-K*np.outer(g,v)
    A[1:4,4] = K*g
    A[4,0] = w*(.5*K*q2-H)
    A[4,1:4] = H*g-K*w*v
    A[4,4] = gamma*w
    Am = A+xt*np.eye(5)
    def flux(z):
        r, m, en = z[0], z[1:4], z[4]
        vel = m/r
        pr = K*(en-.5*(m@m)/r)
        vv = vel@g
        return np.r_[m@g, m*vv+pr*g, (en+pr)*vv] + xt*z
    jac = np.column_stack([flux(U.astype(complex)+1e-30j*np.eye(5)[i]).imag/1e-30 for i in range(5)])
    worst_jac = max(worst_jac, np.linalg.norm(jac-Am)/max(1.,np.linalg.norm(Am)))
    n = g/np.linalg.norm(g)
    axis = np.eye(3)[np.argmin(np.abs(n))]
    t1 = np.cross(n,axis); t1 /= np.linalg.norm(t1)
    t2 = np.cross(n,t1)
    c = math.sqrt(gamma*p/rho)
    def left(du):
        dr, dm, de = du[0], du[1:4], du[4]
        dv = (dm-v*dr)/rho
        dp = K*(de-v@dm+.5*q2*dr)
        return np.array([dr-dp/c**2, t1@dv, t2@dv, dp+rho*c*(n@dv), dp-rho*c*(n@dv)])
    def right(chi):
        dp = .5*(chi[3]+chi[4])
        dr = chi[0]+dp/c**2
        dv = (chi[3]-chi[4])/(2*rho*c)*n+chi[1]*t1+chi[2]*t2
        return np.r_[dr, v*dr+rho*dv, .5*q2*dr+rho*(v@dv)+dp/K]
    L = np.column_stack([left(x) for x in np.eye(5)])
    R = np.column_stack([right(x) for x in np.eye(5)])
    lam = np.diag([w+xt]*3+[w+xt+c*np.linalg.norm(g), w+xt-c*np.linalg.norm(g)])
    worst_inverse = max(worst_inverse, np.linalg.norm(L@R-np.eye(5)))
    worst_eigen = max(worst_eigen, np.linalg.norm(Am@R-R@lam)/max(1.,np.linalg.norm(Am@R)))

def check_moments(coef, offsets, order):
    for k in range(order+1):
        assert sum(a*F(x)**k for a,x in zip(coef,offsets)) == (1 if k==1 else 0), (coef, k)
    return True
fd = {}
for alpha, order in [(-6,5),(0,6),(6,5)]:
    aa = F(alpha)
    coef = [(-1+aa/12)/60,(9-aa/2)/60,(-45+5*aa/4)/60,(-5*aa/3)/60,(45+5*aa/4)/60,(-9-aa/2)/60,(1+aa/12)/60]
    check_moments(coef,range(-3,4),order)
    fd[str(alpha)] = dict(order=order,coefficients=[str(a) for a in coef])
for i, (coef, offsets) in enumerate([
    ([F(-25,12),F(4),F(-3),F(4,3),F(-1,4)],range(0,5)),
    ([F(-1,4),F(-5,6),F(3,2),F(-1,2),F(1,12)],range(-1,4)),
    ([F(1,12),F(-2,3),F(0),F(2,3),F(-1,12)],range(-2,3))]):
    check_moments(coef,offsets,4)
    fd['closure'+str(i+1)] = dict(order=4, coefficients=[str(a) for a in coef])
assert max(worst_jac,worst_eigen,worst_inverse)<1e-12
result = dict(status='PASS', scope='Algebraic manuscript checks only; NOT CFD, Taylor-test, boundary-implementation or convergence validation.', random_admissible_states=32, relative_flux_jacobian_error=worst_jac, relative_eigen_relation_error=worst_eigen, left_right_inverse_error=worst_inverse, finite_difference_exact_moments=fd)
(root/'revision/text_formula_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='finite_difference_exact_moments'}))
