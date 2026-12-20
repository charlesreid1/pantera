from pantera import * 

def mix1():
    T = 873.15
    P = OneAtm
    X = "CO2:2.0, CO:2.0"
    sol = Solution('gri30.yaml')
    sol.TPX = T,P,X
    return sol

def mix2():
    T = 973.15
    P = 3*OneAtm
    X = "CH4:8.0, C2H6:1.0"
    sol = Solution('gri30.yaml')
    sol.TPX = T,P,X
    return sol

def mix3():
    T = 1073.15
    P = 5*OneAtm
    X = "N2:10.0, AR:1.0"
    sol = Solution('gri30.yaml')
    sol.TPX = T,P,X
    return sol

def get_gases_to_mix():
    g1=mix1()
    g2=mix2()
    g3=mix3()
    return [g1,g2,g3]

def test_mixing():
    """Testing getGasMixture function"""
    gs = get_gases_to_mix()
    result = getGasMixture(gs,[1.0,1.0,2.0], model_file='gri30.yaml', gas_phase_name='gri30')

def test_gas2vector():
    """
    Testing conversion of gas to vector representation of composition.
    """
    g = mix1()

    lead_vector = convert_gas_to_composition_vector(g)

    gold_vector = zeros(g.n_species)
    gold_vector[g.species_index('CO2')] = 2.0
    gold_vector[g.species_index('CO')]  = 2.0

    # normalize
    gold_vector = gold_vector/sum(gold_vector)

    assert allclose(gold_vector,lead_vector,1.0e-5)

def test_gas2string():
    """
    Testing conversion of gas to string representation of composition.
    """
    g = mix1()

    lead_string = convert_gas_to_composition_string(g)

    # Compare as dicts so we don't depend on species-name iteration order,
    # which is dictated by mechanism-file order (CO before CO2 in gri30).
    assert convert_composition_string_to_dict(lead_string) == {
        'CO': 0.5,
        'CO2': 0.5,
    }

def test_gas2dict():
    """
    Testing conversion of gas to dict representation of composition.
    """
    g = mix1()

    lead_dict = convert_gas_to_composition_dict(g)

    gold_dict = {}
    gold_dict['CO2'] = 2.0
    gold_dict['CO']  = 2.0

    # normalize
    gold_sum = sum( [gold_dict[k] for k in gold_dict.keys()] )
    for k in gold_dict.keys():
        gold_dict[k] = gold_dict[k]/gold_sum

    assert lead_dict==gold_dict

def test_arrays2dict():
    """
    Testing conversion of species names/fractions arrays to dict representation of composition.
    """
    names = ['CH4','C2H6','H2']
    moleFractions = [0.2,0.4,0.4]
    lead_dict = convert_arrays_to_dict(names,moleFractions)

    gold_dict = {}
    for name, frac in zip(names, moleFractions):
        gold_dict[name] = frac

    assert lead_dict==gold_dict


def test_vector2dict():
    """
    Testing conversion of species vector to species dict.
    """
    g = mix2()

    starting_vector = zeros(g.n_species,)

    starting_vector[g.species_index('CH4')] = 8.0
    starting_vector[g.species_index('C2H6')] = 1.0
    starting_vector = starting_vector/sum(starting_vector)

    lead_dict = convert_composition_vector_to_dict(g,starting_vector)

    gold_dict = {}
    gold_dict['CH4'] = 8.0
    gold_dict['C2H6'] = 1.0

    # normalize
    gold_sum = sum( [gold_dict[k] for k in gold_dict.keys()] )
    for k in gold_dict.keys():
        gold_dict[k] = gold_dict[k]/gold_sum

    assert lead_dict==gold_dict

def test_dict2vector():
    """
    Testing conversion of species dict to species vector.
    """
    g = mix2()

    starting_dict = {}

    starting_dict['CH4'] = 8.0
    starting_dict['C2H6'] = 1.0

    lead_vector = convert_composition_dict_to_vector(g,starting_dict)

    gold_vector = zeros(g.n_species)
    gold_vector[ g.species_index('CH4') ] = 8.0
    gold_vector[ g.species_index('C2H6') ] = 1.0
    gold_vector = gold_vector/sum(gold_vector)

    assert allclose(lead_vector,gold_vector,1.0e-5)
    

def test_string2dict():
    """
    Testing conversion of species string to species dict.
    """
    g = mix2()

    starting_string = "CO2:2.0, CO:2.0"

    lead_dict = convert_composition_string_to_dict(starting_string)

    gold_dict = {}
    gold_dict['CO2'] = 2.0
    gold_dict['CO']  = 2.0

    # normalize
    gold_sum = sum( [gold_dict[k] for k in gold_dict.keys()] )
    for k in gold_dict.keys():
        gold_dict[k] = gold_dict[k]/gold_sum

    print(lead_dict)
    print(gold_dict)

    assert lead_dict==gold_dict

def test_dict2string():
    """
    Testing conversion of species dict to species string.
    """
    g = mix2()



def test_mix_conserves_enthalpy_at_wide_temperature_gap():
    """Mixing 2500 K N2 with 300 K CO2 conserves enthalpy and leaves the inputs alone."""
    hot = Solution('gri30.yaml')
    hot.TPX = 2500.0, OneAtm, "N2:1"
    cold = Solution('gri30.yaml')
    cold.TPX = 300.0, OneAtm, "CO2:1"

    m = mix([hot, cold], [1.0, 3.0])
    H_in = 1.0 * hot.enthalpy_mole + 3.0 * cold.enthalpy_mole
    assert np.isclose(4.0 * m.enthalpy_mole, H_in, rtol=1e-10)
    assert np.isclose(m.mole_fraction('N2'), 0.25)
    assert np.isclose(m.P, OneAtm)
    assert hot.T == 2500.0 and cold.T == 300.0
    assert m.n_reactions == hot.n_reactions


def test_mix_mass_basis_and_pressure():
    a = Solution('gri30.yaml')
    a.TPX = 300.0, OneAtm, "N2:1"
    b = Solution('gri30.yaml')
    b.TPX = 300.0, 3 * OneAtm, "CO2:1"
    m = mix([a, b], [1.0, 1.0], basis='mass')
    assert np.isclose(m.mass_fraction('N2'), 0.5)
    assert np.isclose(m.T, 300.0)
    # mole-weighted pressure: N2 has more moles per kg than CO2
    nA, nB = 1.0 / a.mean_molecular_weight, 1.0 / b.mean_molecular_weight
    assert np.isclose(m.P, (nA * OneAtm + nB * 3 * OneAtm) / (nA + nB))
