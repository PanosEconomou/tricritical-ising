from functools import cached_property
load("coset_fixed_points.sage")


def _string_ct(ct):
    """ Takes in a CartanType and outputs a string """
    if ct.is_irreducible():
        return f"{ct.type()}{ct.rank()}"
    return str(ct)
    

class CosetCFT:
    """A class to represent a WZW coset CFT."""

    def __init__(self, numerator, embedding, levels, central_charge = None):
        self._central_charge = None if central_charge is None else QQ(central_charge)
        self.numerator_levels = levels
        self.numerator_factors = [ CartanType(ct) for ct in numerator.split('x') ]
        self.denominator_levels = [ levels*factor.dynkin_index for factor in embedding.factors ]
        self.denominator_factors = [ CartanType(factor.cartan_type) for factor in embedding.factors ]
        self.factor_projection_matrices = [ factor.projection_matrix for factor in embedding.factors ]
        self._projection_matrix = embedding.projection_matrix
        self.dynkin_indices = [ factor.dynkin_index for factor in embedding.factors ]
        self.numerator = ''.join( [ _string_ct(self.numerator_factors[i]) + '_%dx'%self.numerator_levels[i] \
                for i in range(len(self.numerator_factors)) ] )[:-1]
        self.denominator = ''.join( [ _string_ct(self.denominator_factors[i]) + '_%dx'%self.denominator_levels[i] \
                for i in range(len(self.denominator_factors)) ] )[:-1]


    def __repr__(self):
        return 'WZW coset model ( ' + self.numerator + ' ) / ( ' + self.denominator + ' )'


    @cached_property
    def central_charge(self):
        if self._central_charge is not None:
            return self._central_charge

        return  sum( self.numerator_levels[i] * \
                self.numerator_factors[i].rank()*(self.numerator_factors[i].coxeter_number()+1) \
                / ( self.numerator_levels[i] + self.numerator_factors[i].dual_coxeter_number() ) \
                for i in range(len(self.numerator_factors)) ) \
                \
                - sum( self.denominator_levels[i] * \
                self.denominator_factors[i].rank()*(self.denominator_factors[i].coxeter_number()+1) \
                / ( self.denominator_levels[i] + self.denominator_factors[i].dual_coxeter_number() ) \
                for i in range(len(self.denominator_factors)) )


    @cached_method
    def get_modular_data(self):
        numerator_arg = [ (_string_ct(self.numerator_factors[i]),self.numerator_levels[i]) for i in range(len(self.numerator_levels)) ]
        denominator_arg = [ (_string_ct(self.denominator_factors[i]),self.denominator_levels[i],self.factor_projection_matrices[i]) for i in range(len(self.denominator_levels)) ]
        primaries,S_matrix,T_matrix = get_coset_modular_data(['', numerator_arg, denominator_arg])
        return { 'primaries':primaries, 'S':S_matrix, 'T':T_matrix }

    @property
    def primaries(self):
        return self.get_modular_data()['primaries']

    @property
    def S_matrix(self):
        return self.get_modular_data()['S']

    @property
    def T_matrix(self):
        return self.get_modular_data()['T']
