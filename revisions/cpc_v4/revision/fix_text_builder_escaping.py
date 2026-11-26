from pathlib import Path
R=Path(__file__).resolve().parents[1];p=R/'revision/update_implicit_manuscript.py'
s=p.read_text(encoding='utf-8');a=s.index("change('Zhong and Dong applied");b=s.index('frozen=[',a)
code='''change('Zhong and Dong applied high-order shock-fitting to three-dimensional hypersonic flow over an elliptic cone',
       'Zhong and Dong used a three-dimensional fifth-order shock-fitting scheme for hypersonic flow over a blunt 2:1 elliptic cone','Explicitly attribute the earlier three-dimensional fifth-order scheme')
change('Chen and Fu investigated implicit convergence acceleration, including line relaxation, for high-order shock-fitting',
       'Chen and Fu developed implicit convergence acceleration, including line relaxation, for high-order shock-fitting','Attribute the inherited implicit line-relaxation method')
needle='The steady base-flow solution is compared with the reference data of'
reconstruction=(r'For a dimensional ideal-air interpretation with $R^*=287.05~{@rm J@,kg^{-1}@,K^{-1}}$, these parameters give '
 r'$U_@infty^*=M_@infty@sqrt{@gamma R^*T_@infty^*}=4177.345~{@rm m@,s^{-1}}$ and, using the viscosity law in Section~3.1, '
 r'$@mu_@infty^*=1.288771@times10^{-5}~{@rm Pa@,s}$. The density and pressure reconstructed from the stated Reynolds number are '
 r'$@rho_@infty^*=@Rey@mu_@infty^*/(U_@infty^*L_{@rm ref})=1.859292@times10^{-4}~{@rm kg@,m^{-3}}$ and '
 r'$p_@infty^*=@rho_@infty^*R^*T_@infty^*=10.3000~{@rm Pa}$. These values specify a consistent dimensional embedding of the reported nondimensional case; they are not recovered historical production-input records.'+chr(10)+chr(10))
change(needle,reconstruction+needle,'Provide a reproducible dimensional parabolic freestream without claiming recovered production data')
'''.replace('@',chr(92))
s=s[:a]+code+s[b:];compile(s,str(p),'exec');p.write_text(s,encoding='utf-8')
print('Corrected LaTeX template escaping; builder syntax verified')
