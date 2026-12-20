# Cantera Extensions API

These functions are installed as methods on `cantera.Solution` when Pantera is imported. Call each one on a gas, for example `g.set_state(T_C=25)`.

::: pantera.cantera_monkey_patches
    options:
      members: [mole_fraction, mass_fraction, adiabatic_flame_temperature, set_state]
