"""Gate2R assumption contrasts; frozen reference registry is never changed."""
import numpy as np
from cornea_model.mechanisms import MechanismModel, eigenmodes, equilibrium


class RefinedModel(MechanismModel):
    def __init__(self, document, mechanism, n=160, alpha=1., rho_b=1.):
        super().__init__(document, mechanism, n)
        self.p['lp_epi'] *= alpha
        self.rho_b = rho_b
        self.wr = 3.45

    def beta(self, x):
        # Arithmetic dry-coordinate mean exponent fixed at one.
        s = (1+np.tanh((np.asarray(x)-1/3)/self.mechanism.delta))/2
        return (self.rho_b*(1-s)+s)/((self.rho_b+2)/3)

    def pi(self, w, x):
        if self.rho_b == 1:
            return super().pi(w, x)
        return self.p['a_ant']*self.mechanism.gA*np.exp(-self.wr)*np.exp(-self.beta(x)*(w-self.wr))

    def inverse(self, pi, x):
        if self.rho_b == 1:
            return super().inverse(pi, x)
        w = self.wr-np.log(np.asarray(pi)/(self.p['a_ant']*self.mechanism.gA*np.exp(-self.wr)))/self.beta(x)
        if np.any(w <= 0) or np.any(np.asarray(pi) <= 0):
            raise ValueError('Nonpositive boundary hydration/pressure')
        return w


def spectral_control(model):
    w, _ = equilibrium(model)
    tau = eigenmodes(model, w)['relaxation3_s'][0]
    sensitivities = {}
    # Operator sensitivity at the fixed physical reference state.
    for name in ['lp_endo', 'lp_epi', 'B']:
        vals = []
        old = model.p.get(name)
        mobility = model.mobility
        for sign in [-1, 1]:
            factor = np.exp(sign*.005)
            if name == 'B':
                model.mobility = lambda hydration, x, f=factor: mobility(hydration, x)*f
            else:
                model.p[name] = old*factor
            vals.append(eigenmodes(model, w)['relaxation3_s'][0])
        if name == 'B':
            model.mobility = mobility
        else:
            model.p[name] = old
        sensitivities[name] = float(-(np.log(vals[1])-np.log(vals[0]))/.01)
    den = sensitivities['B']+sensitivities['lp_endo']
    return {'tau_s':float(tau), 'S_B':sensitivities['B'], 'S_Ln':sensitivities['lp_endo'],
            'S_Le':sensitivities['lp_epi'], 'eta':sensitivities['B']/den,
            'D1':model.scales(w)['D1'], 'all_sensitivities_positive':min(sensitivities.values()) >= 0}
