"""
Reaction rate types that Pantera adds to Cantera, loaded by a mechanism file's
``extensions`` section:

.. code:: yaml

    extensions:
    - type: python
      name: pantera.rates

``Hougen-Watson`` is the rate law of a catalytic reaction whose adsorbed species
sit in equilibrium with the gas:

.. code:: yaml

    - equation: CH4 + H2O => CO + 3 H2
      type: Hougen-Watson
      rate-constant: {A: 1.1736e+12, Ea: 240.1 kJ/mol}
      kinetic-orders: {CH4: 1, H2O: 1, H2: -2.5}
      adsorption:
      - {species: {CO: 1}, A: 8.23e-05, dH: -70.65 kJ/mol}
      - {species: {H2O: 1, H2: -1}, A: 1.77e+05, dH: 88.68 kJ/mol}
      denominator-power: 2
      orders: {CH4: 0, H2O: 0}

    r = A exp(-Ea/RT) * prod(p_j ** m_j) * (1 - exp(dG/RT)) / DEN ** n
    DEN = 1 + sum_i A_i exp(-dH_i/RT) * prod(p_j ** s_ij)

with partial pressures p_j in bar and dG the reaction's Gibbs energy change at
the current composition, so 1 - exp(dG/RT) = 1 - Q/K and the reverse rate comes
from the gas thermo. The equation is written ``=>`` with reactant ``orders`` of 0,
so Cantera takes r, in the units of A, as the net rate of progress.
"""

import numpy as np

import cantera as ct

_energy = ct.UnitSystem().convert_activation_energy_to  # a number in J/kmol, or a string with units


class HougenWatsonData(ct.ExtensibleRateData):
    def update(self, soln):
        self.T = soln.T
        self.index = {s: i for i, s in enumerate(soln.species_names)}
        # mole fractions clipped like Cantera's chemical potentials
        self.ln_p = np.log(np.maximum(soln.X, 1e-300)) + np.log(soln.P / 1e5)
        self.mu_RT = soln.chemical_potentials / (ct.gas_constant * soln.T)
        return True


@ct.extension(name="Hougen-Watson", data=HougenWatsonData)
class HougenWatsonRate(ct.ExtensibleRate):
    def set_parameters(self, params, units):
        self.params = {key: params[key] for key in params if key not in ("equation", "type", "orders")}
        k = params["rate-constant"]
        self.A, self.Ea = float(k["A"]), _energy(k["Ea"], "J/kmol")
        self.orders = dict(params["kinetic-orders"])
        self.adsorption = [(dict(a["species"]), float(a["A"]), _energy(a["dH"], "J/kmol"))
                           for a in params.get("adsorption", [])]
        self.power = float(params.get("denominator-power", 1.0))
        reaction = ct.Reaction(equation=params["equation"], rate=ct.ArrheniusRate(1.0, 0.0, 0.0))
        self.nu = dict(reaction.products)
        for s, n in reaction.reactants.items():
            self.nu[s] = self.nu.get(s, 0.0) - n

    def get_parameters(self, params):
        params.update(self.params)

    def eval(self, data):
        RT = ct.gas_constant * data.T
        ln_prod = lambda powers: sum(n * data.ln_p[data.index[s]] for s, n in powers.items())
        dG_RT = sum(n * data.mu_RT[data.index[s]] for s, n in self.nu.items())
        den = 1.0 + sum(A * np.exp(ln_prod(s) - dH / RT) for s, A, dH in self.adsorption)
        # forward minus reverse in logs, finite when a reactant or a product is absent
        drive = np.exp(ln_prod(self.orders)) - np.exp(ln_prod(self.orders) + dG_RT)
        return self.A * np.exp(-self.Ea / RT) * drive / den**self.power
