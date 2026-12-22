"""Posterior of GJ 10840 from the Gaia epochs alone (no Hipparcos): -> out/nohg_gj10840.log"""
import sys; sys.argv = ['x']; from final import *
st, v, M, P0, J, nov = make('gj10840', hg=False); r = best(J, v, (2776., 3500., 5000.), nov); q = r.x; J.eA = J.eA * 1.01; J.reweigh()
print('best P', np.exp(q[0]), flush=True); ch, Sm = J.mcmc(q, 6000, 36); print('tau', Sm.get_autocorr_time(quiet=True).max())
for k, x in dict(P=np.exp(ch[:, 0]), e=ch[:, 1] ** 2 + ch[:, 2] ** 2, m_MJ=np.exp(ch[:, 6]) / 317.83).items(): print(k, np.percentile(x, [2.5, 16, 50, 84, 97.5]).round(3), flush=True)
