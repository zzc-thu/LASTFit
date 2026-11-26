"""Evidence-bounded text revision. v3 is immutable; visible changes are red."""
from pathlib import Path
import re, json, hashlib, shutil, csv

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'review/cpc_new_CPCstyle_CPC_v3_baseline.tex'
TARGET = ROOT / 'cpc_new_CPCstyle_CPC_v4.tex'
if not BASE.exists():
    shutil.copy2(TARGET, BASE)
original = BASE.read_text(encoding='utf-8-sig')
text = original
changes = []

def change(old, new, reason, refs='', inline=False):
    global text
    if text.count(old) != 1:
        raise RuntimeError(f'Expected one match ({text.count(old)}): {old[:95]}')
    marked = r'\rev{' + new + '}' if inline else '\\begin{revision}\n' + new + '\n\\end{revision}'
    text = text.replace(old, marked, 1)
    changes.append(dict(id=f'T{len(changes)+1:02}', reason=reason, review=refs, old=old, new=new))

def para(prefix, new, reason, refs=''):
    matches = [s for s in text.splitlines() if s.startswith(prefix)]
    if len(matches) != 1:
        raise RuntimeError(f'Paragraph match {len(matches)}: {prefix}')
    change(matches[0], new, reason, refs)

para('Hypersonic stability and receptivity analyses require', r'''Hypersonic stability and receptivity analyses require resolved near-wall disturbances and their interaction with a moving bow shock. LASTFit is a three-dimensional Message Passing Interface (MPI)-parallel shock-fitting solver based on high-order finite differences. A fitted shock satisfies the Rankine--Hugoniot relations, and its height, velocity, and acceleration are coupled to the flow field and grid motion. The software includes nonlinear time-domain acoustic forcing and an automatic-differentiation-based linearized Navier--Stokes (LNS) module. Part I treats a calorically perfect gas on body-fitted structured grids with no-slip isothermal or adiabatic walls. Circular-cylinder, parabolic-leading-edge, and inclined blunt-cone calculations provide comparisons of steady fields, derivative smoothness, and acoustic response with published data. The parabolic-leading-edge case also compares nonlinear and LNS temperature responses at one forcing amplitude. A HIFiRE-5-type elliptic-cone application illustrates circumferentially varying nonlinear wall-pressure responses. These results demonstrate the implemented workflow; response comparisons alone do not establish equality of the complete nonlinear and tangent discrete operators.''', '摘要区分现有响应对比与完整离散算子验证，保留三维非线性应用定位。', 'R1.1a/R1.1b/R1.1g')
change(r'Nonlinear acoustic response and LNS evolution share the coupled discretization of flow variables, grid motion, and shock dynamics.', r'Nonlinear acoustic response and LNS evolution retain perturbations of flow variables, grid motion, and shock dynamics; the tangent routines differentiate a dedicated primal implementation.', '程序摘要不再声称已证明两分支完整离散算子相同。', 'R1.1b', True)
para('LASTFit is positioned within this literature', r'''Three-dimensional high-order shock-fitting predates the present software. Zhong and Dong applied high-order shock-fitting to three-dimensional hypersonic flow over an elliptic cone \citep{Zhong13}, while later work extended shock-fitting to chemical or thermal nonequilibrium flows \citep{Prakash11}. Chen and Fu investigated implicit convergence acceleration, including line relaxation, for high-order shock-fitting \citep{Chen20}. These spatial and implicit-method developments provide the basis for the present implementation. More recently, \citet{Zhao25} reported a harmonic LNS shock-fitting formulation for hypersonic receptivity, and HYMOR provided a broader environment for modal, non-modal, and receptivity analyses with automatic linearization and shock-fitting \citep{AntonAlvarez26}. LASTFit contributes a Fortran/MPI software implementation combining three-dimensional nonlinear shock-fitting, time-domain acoustic forcing, and an LNS module that retains the moving-shock perturbations.''', '补足三维历史工作和隐式线松弛归属，收紧软件创新定位。', 'M01/R1.1b')
change(r'Nonlinear time-domain acoustic forcing and LNS evolution on the same moving-shock discretization', r'Nonlinear acoustic forcing and AD-based LNS evolution with moving-shock perturbations', '定位表收紧共用离散算子的断言。', 'R1.1b', True)
change(r'Fortran/MPI high-order finite-difference implementation in which base flow, acoustic forcing, shock motion, and LNS tangent evolution share one discrete shock-fitting framework', r'Fortran/MPI implementation providing base-flow, nonlinear forcing, and tangent-evolution components', '定位表明确软件组件，避免把算子一致性当成已验证结果。', 'R1.1b', True)
para('LASTFit computes smooth steady base flows', r'''LASTFit computes steady base flows and acoustically forced unsteady fields on body-fitted structured grids. Its nonlinear and LNS modules use a moving-shock representation with grid metrics and Rankine--Hugoniot coupling. The fitted shock bounds the smooth post-shock domain, allowing wall-normal disturbance profiles and high-order derivatives to be evaluated without a captured shock layer inside that domain. Part I is restricted to a calorically perfect gas with Sutherland-law viscosity, structured grids, no-slip isothermal or adiabatic walls, and characteristic outlet treatment. The three-dimensional nonlinear application and the spanwise-uniform LNS comparison exercise different parts of this software scope.''', '范围说明不将三维非线性算例等同于三维LNS验证。', 'R1.1b/R1.1g')

change('Density, velocity, and temperature are nondimensionalized by their free-stream values, while pressure is scaled by $\\rho_\\infty^*U_\\infty^{*2}$. The total energy and perfect-gas relation are', r'''A superscript $*$ denotes a dimensional quantity. The reference scales are $L_{\rm ref}$, $U_\infty^*$, $\rho_\infty^*$, and $T_\infty^*$, so that $x=x^*/L_{\rm ref}$, $t=t^*U_\infty^*/L_{\rm ref}$, $\rho=\rho^*/\rho_\infty^*$, and $p=p^*/(\rho_\infty^*U_\infty^{*2})$. Throughout this paper, $M_\infty=U_\infty^*/c_\infty^*$ and $\Rey=\rho_\infty^*U_\infty^*L_{\rm ref}/\mu_\infty^*$ denote the free-stream Mach number and reference Reynolds number. The dimensional unit Reynolds number is $\Rey/L_{\rm ref}$, in ${\rm m}^{-1}$. The total energy and perfect-gas relation are''', '统一无量纲变量、马赫数及参考雷诺数/单位雷诺数的定义。', 'R1.4a/R1.5/M02/M06')
for old in [r'\Ma^2', r'\Ma^2']:
    if old in text:
        # Both occurrences are visibly red; they belong to two separate equations.
        text = text.replace(old, r'\rev{M_\infty^2}', 1)
        changes.append(dict(id=f'T{len(changes)+1:02}', reason='方程中统一自由来流马赫数符号。', review='M02', old=old, new=r'M_\infty^2'))
change(r'with $\mu_0=1.4584\times10^{-6}$ and $S^*=110.33~{\rm K}$. The heat-conductivity coefficient is', r'with $\mu_0=1.4584\times10^{-6}~{\rm kg\,m^{-1}\,s^{-1}\,K^{-1/2}}$, $S^*=110.4~{\rm K}$, and $S=S^*/T_\infty^*$. The heat-conductivity coefficient is', '补Sutherland系数单位和无量纲S定义；110.4与源程序一致。', 'M03')

start = text.index(r'\subsection{Spatial Discretization}')
end = text.index(r'\subsection{Boundary Conditions}', start)
change(text[start:end].rstrip(), r'''\subsection{Spatial Discretization}
\label{sec:spatial-discretization}
The transformed equations are discretized in conservative form in the smooth post-shock domain. For the $\xi$ direction, define the contravariant velocity and acoustic speed by $U_\xi=\xi_xu+\xi_yv+\xi_zw+\xi_t$ and $c_\xi=c|\nabla\xi|$, respectively. The local Lax--Friedrichs splitting is
\begin{equation}
 \hat{\bm F}^{\pm}=\tfrac12(\hat{\bm F}\pm\sigma_\xi\bm U),\qquad
 \sigma_\xi=\frac{\sqrt{U_\xi^2+\delta^2c_\xi^2}+c_\xi}{J},\quad \delta=0.05.
 \label{eq:lf-smooth}
\end{equation}
Here $J$ follows the inverse-Jacobian convention in the transformed fluxes. The square-root regularization replaces $|U_\xi|$ and is differentiable at $U_\xi=0$ for $c_\xi>0$. The same form is used in the other computational directions. The supplied tangent routine differentiates the contravariant velocity, acoustic speed, and metric factors in $\sigma_\xi$; the splitting coefficient is not frozen. With fixed $\delta$, its directional derivative is
\begin{equation}
 \sigma_\xi'=\frac{U_\xi U_\xi'+\delta^2c_\xi c_\xi'}{J\sqrt{U_\xi^2+\delta^2c_\xi^2}}
 +\frac{c_\xi'}J-\frac{\sigma_\xi J'}J.
 \label{eq:lf-tangent}
\end{equation}

The fifth-order interior upwind derivatives follow \citet{Zhong98}. On a uniform computational mesh,
\begin{equation}
 D_\alpha f_i=\frac{1}{\Delta\xi}\sum_{m=-3}^{3}a_m(\alpha)f_{i+m},
 \label{eq:fd-family}
\end{equation}
where the coefficients, ordered from $m=-3$ to $3$, are
\begin{equation}
\begin{split}
60\bm a(\alpha)=\big(&-1+\alpha/12,\ 9-\alpha/2,\ -45+5\alpha/4,\\
&-5\alpha/3,\ 45+5\alpha/4,\ -9-\alpha/2,\ 1+\alpha/12\big).
\end{split}
\end{equation}
The positive and negative split fluxes use $\alpha=-6$ and $+6$, respectively. The central derivative uses $\alpha=0$ and has sixth-order interior accuracy. At the first three points next to a physical endpoint, the first-derivative closures have coefficient vectors
\begin{equation}
\begin{aligned}
\bm b_1&=(-25/12,\ 4,\ -3,\ 4/3,\ -1/4),\\
\bm b_2&=(-1/4,\ -5/6,\ 3/2,\ -1/2,\ 1/12),\\
\bm b_3&=(1/12,\ -2/3,\ 0,\ 2/3,\ -1/12).
\end{aligned}
\label{eq:fd-closures}
\end{equation}
Their offsets relative to the evaluation point are $0{:}4$, $-1{:}3$, and $-2{:}2$, respectively; each sum is divided by the computational spacing. Opposite endpoints use reflected coefficients with the derivative sign reversed. These closures are fourth-order first-derivative formulas. Periodic and polar overlaps instead supply the corresponding stencil data.

Viscous derivatives are evaluated in two stages: central first derivatives of the primitive variables are transformed to Cartesian gradients to form stresses and heat fluxes; the transformed viscous fluxes are then differentiated with the central operator. Thus the second derivatives arise through flux construction and differentiation rather than a separate direct second-derivative stencil. The quoted fifth- and sixth-order accuracies describe interior formulas, not an observed global convergence rate. Metric terms are evaluated on the instantaneous shock-fitting grid. The LNS module differentiates a dedicated primal residual with these metric dependencies; equivalence to the production nonlinear residual must also include its boundary and polar branches.''', '补齐LF平滑及其导数、迎风参数/七点系数、四阶边界闭合与黏性二次导数的实现方式。', 'R1.1f/R1.7/R1.2/R1.1b')

para('Figure \\ref{fig:residual_history} compares explicit', r'''The convergence monitor is based on the accepted conservative-variable update, rather than the norm of the semi-discrete right-hand side. For component $m$, the implemented diagnostic is
\begin{equation}
 \mathcal D_m=\frac{1}{P}\sum_{r=1}^{P}\frac{1}{N_r}
 \sum_{(i,j,k)\in\Omega_r}|\Delta U_{m,i,j,k}|,
 \label{eq:update-monitor}
\end{equation}
where $P$ is the number of MPI ranks and $\Omega_r$ contains the local owned points with $2\le j\le N_y-1$; $N_r$ is their number. The monitor reports density ($m=1$) and total-energy density ($m=5$). It is an average of local mean absolute updates, with neither volume weighting nor division by the initial value; it equals a global point average only for equal local point counts. For RK4, $\Delta\bm U$ includes the time-step-weighted stage sum; for implicit marching, it is the accepted correction. Figure \ref{fig:residual_history} compares update-based convergence histories. The implicit case uses a CFL number greater than 5, compared with at most 1 for the explicit case, and reaches small updates in fewer iterations. An update history alone does not determine spatial error or wall-clock speedup.''', '给出监控器实际计算定义及MPI加权，明确更新量与PDE残差区别。', 'M05/R1.8')
change('Convergence history of base-flow calculations using the high-order shock-fitting method.', r'Update-based convergence histories for the circular-cylinder base flow; the monitor is defined in Eq.~\eqref{eq:update-monitor}.', '修改收敛图图注；原图内符号待后处理同步。', 'M05', True)
para('The first equation contains the tangent', r'''The first equation contains perturbations of the transformed residual and its moving-grid metrics. The second equation is $H'_\tau=V'$, and the third contains perturbations of the shock acceleration. In Eq.~\eqref{eq:lns}, $\bm R$ and $a_s$ denote the dedicated primal functions supplied to automatic differentiation. The production nonlinear flux routine and this primal routine are separate implementations. Differentiating the latter does not by itself establish equality to the derivative of every outlet, polar-axis, or other branch of the former. The block form and consistency criteria in \ref{app:implicit-lns-details} distinguish this operator-level requirement from a comparison of forced responses.''', '明确AD原函数与生产NS残差为独立实现，不声称未经验证的边界/极轴一致性。', 'R1.1b/R1.1d')
para('The linearized residual and shock-acceleration terms', r'''The tangent residual and shock acceleration are evaluated as Jacobian actions without assembling a dense global matrix. Generated TAPENADE routines are supplied with the source. Their availability does not replace an end-to-end regeneration procedure with specified inputs and differentiation options.''', '区分提供生成文件与已验证可再生成流程。', 'R1.1b')
para('The LNS boundary data are the linear counterparts', r'''The intended LNS boundary data are the first-order perturbations of the shock, wall, and outlet conditions about the base state. At the shock, the prescribed upstream disturbance enters the tangent Rankine--Hugoniot relation. Wall velocity perturbations satisfy no slip, with the thermal perturbation determined by the selected wall model. Outlet characteristic corrections and polar continuation must be checked as parts of the complete discrete tangent operator, including the $H'$- and $V'$-dependent metric terms.''', '将边界一致性由既成结论改为明确的完整离散要求。', 'R1.1b/R1.1g')
change('The LNS module treats small-amplitude stability and receptivity problems in which nonlinear perturbation interactions are negligible. Section \\ref{sec:validation} assesses response-level consistency through a small-amplitude nonlinear/LNS comparison.', r'The LNS module isolates first-order responses and supports linear superposition about a fixed base flow. These properties motivate its use independently of whether its present implementation is faster than nonlinear time integration. Section~\ref{sec:validation} reports a response-level comparison at one forcing amplitude; it does not establish an asymptotic error law.', '补LNS用途，避免暗示计算效率优势或已证渐近线性。', 'R1.8/R1.1e', True)
para('The residual history in Figure', r'''Figure \ref{fig:residual_history} is obtained from the circular-cylinder benchmark. The density and total-energy update diagnostics decrease by more than ten orders of magnitude to a numerical plateau. For the stated grid and flow conditions, implicit pseudo-time marching requires fewer iterations. The subsequent validation figures use the converged implicit solution. This iterative-convergence comparison is distinct from a spatial refinement study.''', '收紧圆柱残差、舍入平台和收敛精度表述。', 'M05/R1.2/R1.8')

old = "  |\\rho_\\infty'|=|p_\\infty'|/\\gamma=|u_\\infty'|M_\\infty=\\epsilon M_\\infty,\n  \\qquad |s_\\infty'|=|v_\\infty'|=0,"
new = r"|u_\infty'|=\epsilon,\quad |\rho_\infty'|=\epsilon M_\infty,\quad |p_\infty'|=\epsilon/M_\infty,\quad |s_\infty'|=|v_\infty'|=0,"
change(old, new, '按rho U²压力尺度修正快声波幅值关系。', 'R1.5', True)
change(r'where $\epsilon=5\times10^{-4}$.', r'where $\epsilon=5\times10^{-4}$. Since $p_\infty=1/(\gamma M_\infty^2)$, the relative pressure amplitude is $|p_\infty^\prime|/p_\infty=\gamma M_\infty\epsilon$. Normalization by $p_\infty^*$ must therefore be distinguished from normalization by $\rho_\infty^*U_\infty^{*2}$.', '补相对来流压力幅值，区分两种压力尺度。', 'R1.5')
para('The forcing period is $T_f=', r'''The forcing period is $T_f=2\pi/\omega$. In the present normalization the fast-acoustic phase speed is $c_\infty=1+1/M_\infty$. Harmonic analysis requires a window in which the monitored response has become periodic. Repeatability of the complex first-harmonic response over successive periods provides a station-dependent check; an instantaneous contour does not establish that condition. The stored parabolic-case fields are sampled with $\Delta t_s=0.03$. For an integer-period analysis window, the coefficient convention is''', '删除未经记录核实的“五周期且已完全周期化”断言，保留采样值并写清提取定义。', 'R1.1c/R1.4c')
para('Figure \\ref{fig:para_inst_pert} presents', r'''Figure \ref{fig:para_inst_pert} presents an instantaneous streamwise-velocity perturbation. The contours show interaction of the incident fast acoustic wave with the fitted bow shock and the resulting post-shock disturbance field. This snapshot provides qualitative spatial information; quantitative comparison uses the temperature harmonic profiles below.''', '瞬时云图不再单独证明时间周期状态。', 'R1.4c')
change("Instantaneous streamwise-velocity perturbation contours, $u'$, after the parabolic leading-edge receptivity calculation reaches a time-periodic state under incident fast-acoustic forcing. The contours are shown on several spanwise slices of the shock-fitting computational domain.", "Instantaneous streamwise-velocity perturbation contours, $u'$, under incident fast-acoustic forcing, shown on several spanwise slices of the shock-fitting domain.", '对应调整瞬时云图图注。', 'R1.4c', True)
para('The first-harmonic temperature amplitude is extracted', r'''The temperature harmonic profiles are extracted along the two wall-normal grid lines in Figure \ref{fig:para_lns}. Their wall intercepts correspond approximately to $y_w=0.27$ and $0.41$, or $x_w=-0.70$ and $-0.33$ in the coordinates of Figure \ref{fig:para_steady_compare}. The plotted quantity is $A_T(\eta)=|\hat T_1(\eta)|/\epsilon$, where $T'=T^*/T_\infty^*-\bar T$ and $\epsilon=5\times10^{-4}$. The plotted profiles compare the wall-normal response with the reference data of \citet{Zhong01}. Station coordinates, coefficient conventions, and sampling windows must be matched before assigning the observed offsets to a physical or numerical cause.''', '保留两站位和归一化定义，删除没有隔离证据的误差原因猜测。', 'R1.1a/R1.1c')
para('The same parabolic-leading-edge base flow', r'''Figure \ref{fig:para_lns} compares the LNS and nonlinear temperature responses with the reference data for the parabolic leading edge. At the reported forcing amplitude, Table~\ref{tab:para_lns_error} gives a 3.90\% LNS--nonlinear relative error at $x_w\approx-0.70$. That value characterizes the tabulated station only; the downstream profile at $x_w\approx-0.33$ must be assessed separately. The displayed response comparison at one amplitude is not a Taylor test of the coupled discrete residual and shock acceleration, nor a validation of three-dimensional LNS evolution.''', '报告已知3.90%仅对应第一站；撤回两站都密切一致的过强结论。', 'R1.1a/R1.1e/R1.1g')
para('The unsteady calculation evaluates the acoustic-forcing', r'''The unsteady calculation applies a planar fast acoustic disturbance to the three-dimensional base flow. Its nominal wave number is $k_\infty=3700$ and its amplitude is $\epsilon=5\times10^{-4}$. With the length and time scales defined in Section~3.1, $\omega=k_\infty c_\infty$, $f_0=\omega/(2\pi)$, $k_\infty=k_\infty^*L_{\rm ref}$, and $f_0=f_0^*L_{\rm ref}/U_\infty^*$. The forcing frequency is defined by this phase relation, not by the location of the largest sampled Fourier bin. The disturbance enters through the upstream state at the fitted shock; no wall forcing is applied. The circumferentially varying base flow produces a three-dimensional response even for a planar incident wave. The stored wall-pressure histories have a reported sampling interval of $\Delta t_s=2.0\times10^{-4}$ in the output-time convention. Local periodicity and agreement between that time convention and the phase used by the forcing must be established before interpreting harmonic amplitudes and phases.''', '写清强迫频率与谱峰频率区别；删除不自洽的666.67强迫频率指定及未量化周期化断言。', 'R1.3/R1.4a/R1.4b/R1.4c')
change('(a) late-time perturbation histories at representative stations', '(a) perturbation histories including the startup interval at representative stations', '图13(a)包含起动段，删除late-time误称。', 'M11', True)
para('where $\\hat p(f)$ is the discrete Fourier coefficient', r'''where $\hat p(f)$ is the discrete Fourier coefficient of the nondimensional wall-pressure perturbation and $\epsilon$ is the imposed velocity-amplitude parameter. This normalization permits comparison in input-amplitude units and does not constrain a spectral peak to unity. The spectra at $x^*\approx0.236$, $0.851$, and $2.235$ mm show dominant low-frequency peaks and additional spectral content. The peak-bin frequencies in Table~\ref{tab:hifire_harmonic_scaling} are estimates from different finite windows. Their displacement from each other must not be interpreted as a change in the imposed forcing frequency. Classification of the response as asymptotically linear or nonlinear requires matched-window estimates at the prescribed $f_0$ and $2f_0$ and their amplitude dependence.''', '保留现有谱结果而撤回仅凭谱形进行线性/非线性分类的结论。', 'R1.3/R1.4b')
change('HIFiRE-5 wall-pressure harmonic metrics used to check the spectrum normalization and amplitude dependence. The long- and short-axis amplitudes are averages over the two corresponding principal meridians.', 'Reported finite-window HIFiRE-5 wall-pressure spectral estimates. The long- and short-axis amplitudes are averages over the two corresponding principal meridians; peak-bin frequencies are not prescribed forcing frequencies.', '表注明确旧数据为有限窗口谱估计，不能视作强迫频率校准。', 'R1.3', True)
change('Late frames', 'Retained frames', '不将不同截断窗口自动称为晚期周期窗口。', 'R1.3', True)
change('Dominant $f$', 'Peak-bin $f$', '表头区分谱峰频率和强迫频率。', 'R1.3', True)
para('Table \\ref{tab:hifire_harmonic_scaling} summarizes', r'''For the reported sampling interval $\Delta t_s=2.0\times10^{-4}$, the different retained windows have different Fourier-bin spacings. The previously extracted second-harmonic-to-fundamental ratios are approximately 0.042 for E-4, 0.025--0.030 for E-3, and 0.238--0.278 for E-2. In particular, the E-4 ratio exceeds the E-3 value. These finite-window estimates alone therefore do not establish a monotonic harmonic-scaling law. A consistent comparison requires common coefficient conventions, resolved sampling, verified local periodicity, and extraction at the prescribed frequencies.''', '正面说明E4比例高于E3，取消未经统一窗口验证的强非线性定论。', 'R1.3')

para('LASTFit Part I integrates nonlinear time-domain', r'''LASTFit Part I provides a three-dimensional Fortran/MPI shock-fitting workflow for perfect-gas base flows and acoustically forced responses. The moving shock is coupled to the flow field through its height, velocity, acceleration, and grid metrics. The software includes explicit and implicit nonlinear advancement and an AD-based LNS module retaining moving-shock perturbations. Its contribution is the implementation and organization of these components, building on established high-order shock-fitting and implicit line-relaxation methods.''', '结论明确贡献及方法归属，不声称已证明完整共享算子。', 'M01/R1.1b')
para('The benchmark cases assess individual components', r'''The circular-cylinder and parabolic-leading-edge benchmarks compare steady fields, derivative smoothness, and acoustic responses with available reference data. The parabolic-leading-edge case supplies an LNS--nonlinear response comparison at one amplitude. The inclined blunt cone exercises asymmetric base-flow and polar-axis treatment, while the HIFiRE-5-type elliptic cone illustrates circumferentially varying nonlinear wall-pressure responses. These demonstrations establish the reported application scope; observed grid order, full discrete tangent consistency, and three-dimensional LNS response accuracy require separate quantitative evidence.''', '结论按实际证据陈述，不把非线性三维算例作为三维LNS验证。', 'R1.1e/R1.1g/R1.2')

# Mapping function only: wall-normal physical distance h in figures remains unchanged.
for begin, finish in [(r'\subsection{Shock-Fitting Formulation}', r'\subsection{Spatial Discretization}'), (r'\section{Discrete Coupling of Moving-Shock Variables}', r'\begin{landscape}')]:
    a, b = text.index(begin), text.index(finish, text.index(begin))
    part = text[a:b]
    new = re.sub(r'(?<![A-Za-z\\])h(?=[(_=])', r'\\rev{g}', part)
    new = new.replace('Hh', r'H\rev{g}').replace('Vh', r'V\rev{g}').replace(r'\right)h', r'\right)\rev{g}')
    if new != part:
        changes.append(dict(id=f'T{len(changes)+1:02}', reason='将网格分布函数h统一改为g，保留物理壁面距离h。', review='M04', old=part, new=new))
        text = text[:a] + new + text[b:]

a = text.index(r'\begin{landscape}')
b = text.index(r'\end{landscape}', a) + len(r'\end{landscape}')
change(text[a:b], r'''\section{Characteristic Decomposition in a Moving Coordinate}
\label{app:characteristic}
Let $\bm v=(u,v,w)^T$, $\bm g=\nabla\xi$, $w_\xi=\bm v\cdot\bm g$, $q^2=\bm v\cdot\bm v$, $K=\gamma-1$, and $H_{\rm tot}=E+p/\rho$. Here $H_{\rm tot}$ is total enthalpy and is distinct from the shock height $H$. For $\bm U=(\rho,\rho\bm v,\rho E)^T$, the stationary contracted Euler-flux Jacobian is
\begin{equation}
\bm A_0=\frac{\partial(\xi_x\bm F_1^{\rm inv}+\xi_y\bm F_2^{\rm inv}+\xi_z\bm F_3^{\rm inv})}{\partial\bm U}
=\begin{bmatrix}
0&\bm g^T&0\\
\tfrac12Kq^2\bm g-w_\xi\bm v & w_\xi\bm I+\bm v\bm g^T-K\bm g\bm v^T &K\bm g\\
w_\xi(\tfrac12Kq^2-H_{\rm tot})&H_{\rm tot}\bm g^T-Kw_\xi\bm v^T&\gamma w_\xi
\end{bmatrix}.
\label{eq:characteristic-jacobian}
\end{equation}
The matrix is displayed in $1+3+1$ block form, with conservative-variable increments as column vectors. At fixed metrics, the moving-coordinate Jacobian is $\bm A_m=\bm A_0+\xi_t\bm I$. The derivative of $\hat{\bm F}=(\bm g\cdot\bm F+\xi_t\bm U)/J$ with respect to $\bm U$ is $\bm A_m/J$; with respect to $\bm U/J$, it is $\bm A_m$. Thus the spatial contraction $w_\xi$ and moving-coordinate velocity $U_\xi=w_\xi+\xi_t$ must be distinguished.

An explicit characteristic basis can be specified without introducing undefined auxiliary matrices. Define $\bm n=\bm g/|\bm g|$ and two mutually orthogonal unit tangents $\bm t_1,\bm t_2$ perpendicular to $\bm n$. For an increment $\delta\bm U=(\delta\rho,\delta\bm m,\delta(\rho E))^T$, set
\begin{equation}
\delta\bm v=\frac{\delta\bm m-\bm v\delta\rho}{\rho},\qquad
\delta p=K\left[\delta(\rho E)-\bm v\cdot\delta\bm m+\tfrac12q^2\delta\rho\right],
\end{equation}
and $c=\sqrt{\gamma p/\rho}$. The left transformation $\bm L$ is defined by
\begin{equation}
\bm\chi=\bm L\delta\bm U=
\begin{bmatrix}
\delta\rho-\delta p/c^2\\
\bm t_1\cdot\delta\bm v\\
\bm t_2\cdot\delta\bm v\\
\delta p+\rho c\bm n\cdot\delta\bm v\\
\delta p-\rho c\bm n\cdot\delta\bm v
\end{bmatrix}
=\begin{bmatrix}\chi_0&\chi_{t1}&\chi_{t2}&\chi_+&\chi_-\end{bmatrix}^T.
\end{equation}
Its inverse $\bm R$ follows from
\begin{equation}
\begin{aligned}
\delta p&=(\chi_++\chi_-)/2, & \delta v_n&=(\chi_+-\chi_-)/(2\rho c),\\
\delta\rho&=\chi_0+\delta p/c^2, & \delta\bm v&=\delta v_n\bm n+\chi_{t1}\bm t_1+\chi_{t2}\bm t_2,\\
\delta\bm m&=\bm v\delta\rho+\rho\delta\bm v, &
\delta(\rho E)&=\tfrac12q^2\delta\rho+\rho\bm v\cdot\delta\bm v+\delta p/K.
\end{aligned}
\end{equation}
Consequently, $\bm L\bm R=\bm I$, $\bm A_m=\bm R\bm\Lambda_m\bm L$, and
\begin{equation}
\bm\Lambda_m=\mathrm{diag}\big(U_\xi,U_\xi,U_\xi,U_\xi+c|\bm g|,U_\xi-c|\bm g|\big).
\end{equation}
The eigenvalues of $\bm A_0$ instead contain $w_\xi$. The characteristic amplitudes and any imposed relaxation term must use the same eigenvector normalization; arbitrary rescaling of a characteristic variable requires rescaling its boundary condition.''', '重写附录B：纠正Jacobian转置/动网格特征速度，完整定义左右变换并区分总焓与激波高度。', 'R1.7/M04')

criteria = r'''
\begin{revision}
\subsection{Discrete tangent consistency criteria}
Define the complete state $\bm Q=(\bm U,H,V)^T$ and right-hand side $\mathcal F(\bm Q)=(\bm R,V,a_s)^T$. Let $\mathcal F_{\rm NS}$ be the production nonlinear implementation, $\mathcal F_{\rm AD}$ the primal supplied to differentiation, and $\mathcal L_{\rm AD}$ its tangent action. A consistency assessment must distinguish agreement between the two primal implementations from correctness of the generated derivative.

For a physically admissible base state $\bm Q_0$ and a perturbation direction $\bm d$ satisfying the boundary constraints, define
\begin{equation}
\begin{aligned}
E_0&=\|\mathcal F_{\rm NS}(\bm Q_0)-\mathcal F_{\rm AD}(\bm Q_0)\|,\\
E_{\rm AD}(a)&=\|\mathcal F_{\rm AD}(\bm Q_0+a\bm d)-\mathcal F_{\rm AD}(\bm Q_0)-a\mathcal L_{\rm AD}\bm d\|,\\
E_{\rm NS}(a)&=\|\mathcal F_{\rm NS}(\bm Q_0+a\bm d)-\mathcal F_{\rm NS}(\bm Q_0)-a\mathcal L_{\rm AD}\bm d\|.
\end{aligned}
\label{eq:taylor-criteria}
\end{equation}
For a smooth correct tangent, $E_{\rm AD}(a)=O(a^2)$ before round-off dominates. The same behavior of $E_{\rm NS}$ additionally tests consistency with the production residual. $E_0$ is reported separately and must not be subtracted silently to conceal different base-state residuals. Component scales are fixed independently of $a$, and errors are reported separately for the interior, wall, outlet, polar overlap, and shock acceleration. Directions perturbing $\bm U$, $H$, and $V$ separately and jointly distinguish the sources of disagreement. These equations specify verification criteria, not completed Taylor-test results.

For matched nonlinear and LNS initial/boundary data at forcing amplitude $\epsilon$, the finite-time instantaneous difference satisfies $\bm Q_{\rm NS}-\bm Q_0-\bm Q'_{\rm LNS}=O(\epsilon^2)$ when the tangent is consistent and discretization and iterative errors are smaller. Hence an input-amplitude-normalized absolute difference is expected to be $O(\epsilon)$. A first-harmonic-only difference can have a different leading order when quadratic terms contribute only to the mean and second harmonic. At least three amplitudes, matched time windows, and separate time-step refinement are needed to identify the relevant scaling rather than inferring it from one response plot.
\end{revision}
'''
anchor = r'\begin{thebibliography}{00}'
text = text.replace(anchor, criteria + '\n' + anchor)
changes.append(dict(id=f'T{len(changes)+1:02}', reason='补附录C：两种原函数和残差/激波加速度Taylor检验、分区误差及幅值渐近标准；明确未完成检验。', review='R1.1b/R1.1d/R1.1e', old='', new=criteria))

# Visible pending errors are NOT silently fixed with guessed production inputs.
pending = [
 ('OUTLET', r'At a subsonic outlet,', 'R1.6: verify target-pressure normalization and characteristic scaling against both branches before editing the formula or claiming agreement.'),
 ('PARABOLA_RE', r'with $b^*=40', 'M06: verify whether 6026.6 is Re_ref or dimensional unit Reynolds number from the production Config.cfg; do not infer dimensional density.'),
 ('HIFIRE_SCALE', r'The unsteady calculation applies a planar', 'R1.4: production L_ref, forcing phase/time convention, actual steps and windows still require provenance. Do not relabel output bins as forcing frequency.'),
]
for key, prefix, note in pending:
    pos = text.index(prefix)
    text = text[:pos] + f'% REVISION_PENDING[{key}] {note}\n' + text[pos:]

macros = r'''
% Revision convention requested by the author: all additions/replacements vs v3 are red.
\DeclareRobustCommand{\rev}[1]{{\color{red}\hypersetup{linkcolor=red,citecolor=red,urlcolor=red}#1}}
\newenvironment{revision}{\color{red}\hypersetup{linkcolor=red,citecolor=red,urlcolor=red}}{}
\pdfstringdefDisableCommands{\def\rev#1{#1}}
\setlength{\emergencystretch}{1em}
'''
text = text.replace(r'\begin{document}', macros + '\n' + r'\begin{document}', 1)
TARGET.write_text(text, encoding='utf-8', newline='\n')
(ROOT/'revision/text_changes.json').write_text(json.dumps(changes, ensure_ascii=False, indent=2), encoding='utf-8')
manifest = dict(baseline_tex_sha256=hashlib.sha256(BASE.read_bytes()).hexdigest(), revised_tex_sha256=hashlib.sha256(TARGET.read_bytes()).hexdigest(), change_groups=len(changes), rule='All visible additions/replacements are red; deleted/replaced source is recorded in text_changes.json.', cfd_runs=0, images_changed=0)
(ROOT/'revision/text_revision_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(manifest, ensure_ascii=False))
