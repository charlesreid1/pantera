# Gases API

::: pantera.gases.BottledGases
    options:
      members: [Air, GRI30, SanDiego, MethaneAir]

::: pantera.gases.CanteraCompositionUtils
    options:
      members:
        - convert_gas_to_composition_vector
        - convert_gas_to_composition_dict
        - convert_gas_to_composition_string
        - convert_arrays_to_dict
        - convert_composition_vector_to_dict
        - convert_composition_dict_to_vector
        - convert_composition_string_to_dict
        - convert_composition_dict_to_string

::: pantera.gases.CanteraGasUtils
    options:
      members: [getGasMixture, mixture_TPX]
