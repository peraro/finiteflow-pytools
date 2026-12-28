'''FF2SE: tools for using FiniteFlow with SymEngine.

FF2SE includes some utilities to facilitate the combined usage of
FiniteFlow and SymEngine.

Note that this is NOT a full SymEngine <-> FiniteFlow interface.

'''


import symengine as _s
from collections import defaultdict as _defdict
import ff2cas as _ff2cas
import _ff2symse_common


# Utilities

class GenPolyRules:
    '''Class used to generate CoefficientRules for many polynomials
    depending on the same set of variables.  It makes things more
    efficient by caching some common data.

    '''

    def __init__(self, variables, cache=True, analytic_exponents=False):
        self._varpos = dict((v, i) for i, v in enumerate(variables))
        self._pows = dict()  # {z^a: (position of z as in _varpos, a)}
        self._mons = dict()  # {monomial: (exponents, extra_factors)}
        self._zeroes = list(0 for v in variables)
        self._cache = cache
        self._analytic_exponents = analytic_exponents

    def coefficient_rules(self, poly):
        Integer = _s.Integer
        Add = _s.Add
        Mul = _s.Mul
        Pow = _s.Pow
        varpos = self._varpos
        pows = self._pows
        mons = self._mons
        zeroes = self._zeroes
        cache = self._cache
        analytic_exponents = self._analytic_exponents

        one = Integer(1)

        p = _s.sympify(poly).expand()
        if type(p) is Add:
            p = p.as_coefficients_dict()
            # note: .as_coefficients_dict() includes the constant term
            # even if the coefficient is zero
            if p[one] == 0:
                del p[one]
        else:
            p = {p: one}

        crules = _defdict(list)

        for term, cc in p.items():
            mon = mons.get(term)

            if mon is None:
                exponents = list(zeroes)
                extra_facts = list()
                factors = term.args if type(term) is Mul else (term,)

                for fact in factors:
                    pos_and_exp = pows.get(fact)

                    if pos_and_exp is None:
                        if type(fact) is Pow:
                            this_varpos = varpos.get(fact.base)
                        else:
                            this_varpos = varpos.get(fact)

                        if this_varpos is not None:

                            if type(fact) is not Pow:
                                exp = exponents[this_varpos] = 1
                            else:
                                exp = fact.exp
                                if exp.is_Integer:
                                    exp = int(exp)
                                elif analytic_exponents:
                                    exp = exp.expand()
                                    if exp.is_Integer:
                                        exp = int(exp)
                                else:
                                    raise ValueError("Non-integer exponents")
                                exponents[this_varpos] = exp

                            pows[fact] = (this_varpos, exp)

                        else:
                            # no variable found
                            extra_facts.append(fact)

                    else:
                        exponents[pos_and_exp[0]] = pos_and_exp[1]

                exponents = tuple(exponents)
                if cache:
                    mons[term] = (exponents, extra_facts)

            else:
                exponents, extra_facts = mon

            if extra_facts:
                cc = Mul(cc, *extra_facts)
            crules[exponents].append(cc)

        return dict((exp, Add(*ccs) if len(ccs) > 1 else ccs[0])
                    for exp, ccs in crules.items())

    def _to_poly_data(self, poly, applyfun):
        return list((str(applyfun(c)), e) for e, c in
                    self.coefficient_rules(poly).items())

    def _to_fun_data(self, fun, applyfun):
        # num, den = fun.as_numer_denom()
        num, den = FastNumerDenom(fun)
        return (self._to_poly_data(num, applyfun),
                self._to_poly_data(den, applyfun))


def CoefficientRules(poly, variables, analytic_exponents=False):
    gen = GenPolyRules(variables, cache=False,
                       analytic_exponents=analytic_exponents)
    return gen.coefficient_rules(poly)


def FromCoefficientRules(polyrules,variables):
    Mul = _s.Mul
    Add = _s.Add
    # caching powers of variables for performance
    vpows = tuple(
        dict((e, z**e) for e in set(exponents))
        for z, exponents in zip(variables, zip(*polyrules))
    )
    return Add(*(cc * Mul(*(v[e] for v,e in zip(vpows,exps) if e)) \
                 for exps,cc in polyrules.items()))


def LCoefficientList(expr, varset):
    Add = _s.Add
    Mul = _s.Mul
    Pow = _s.Pow

    if not type(varset) is set:
        raise TypeError("Variables must be passed as a set")
    if expr.is_Equality:
        if len(expr.args) != 2:
            raise ValueError("Equalities must have 2 arguments")
        exprl = zip(expr.args, (True, False))
    else:
        exprl = ((expr, False),)

    crules = _defdict(list)
    constterm = list()

    for (arg, neg) in exprl:

        if type(arg) is Add:
            terms = arg.args
        else:
            terms = (arg,)

        for term in terms:
            thisvar = None
            if type(term) is Mul:
                facts = term.args
            else:
                facts = (term,)

            for fact in facts:
                if fact in varset:
                    if thisvar is None:
                        thisvar = fact
                    else:
                        raise ValueError("Input not linear in the variables")
                elif type(fact) is Pow and fact.base in varset:
                    raise ValueError("Input not linear in the variables")

            if thisvar is None:
                constterm.append(-term if neg else term)
            else:
                crules[thisvar].append(-term/thisvar if neg else term/thisvar)

    return (dict((v, Add(*coeffs) if len(coeffs) > 1 else coeffs[0])
                 for v, coeffs in crules.items()),
            Add(*constterm))


def Together(expr):
    '''Put expression under common denominator.'''
    return _ff2symse_common.Together(_s,expr)

def FastNumerDenom(expr):
    '''Return numerator and denominator, assuming the input is a
    product of polynomials raised to integer powers.'''
    return _ff2symse_common.FastNumerDenom(_s,expr)


# Implementation of CAS object

class _CAS(_ff2cas.CAS):

    def __init__(self):
        self.Add = _s.Add
        self.Mul = _s.Mul

    def Rational(self,numstr):
        if '/' in numstr:
            n, d = numstr.split('/')
            return _s.Rational(n, d)
        return _s.Integer(numstr)

    def LCoefficientLists(self,variables,eqs):
        varset = set(variables)
        for eq in eqs:
            a,b = LCoefficientList(eq, varset)
            yield (a,-b)

    def ToRatFunListData(self, variables, functions,
                         applyfun=_ff2cas.identity):
        gen = GenPolyRules(variables)
        return list(gen._to_fun_data(fun, applyfun) for fun in functions)

    def VariablesIn(self,expr):
        return expr.free_symbols

    def IsZero(self,expr):
        return expr.is_zero


_cas = _CAS()



# Definition of CAS functions

def ToRatFunList(variables, functions):
    '''Convert a list of rational functions from SymEngine into a
    fflow.RatFunList

    '''
    return _cas.ToRatFunList(variables, functions)

def ToIdxRatFunList(variables, functions, indexes=None):
    '''Convert a list of rational functions from SymEngine into a
    fflow.IdxRatFunList

    '''
    return _cas.ToIdxRatFunList(variables, functions, indexes)

def FromRatFunList(variables, functions):
    '''Convert a fflow.IdxRatFunList into a list of SymEngine rational
    functions.'''
    return _cas.FromRatFunList(variables, functions)

def FromRatNumList(nums):
    '''Convert a list strings into SymEngine rational numbers.'''
    return _cas.FromRatNumList(nums)

def ToRatNumList(nums):
    '''Convert a list of SymEngine rational numbers into strings.'''
    return _cas.ToRatNumList(nums)

def ToRatFunListFromCoeffs(coeffs, variables, functions):
    '''Convert a list of rational functions with symbolic coefficients
    from SymEngine into a fflow.RatFunList which can be used in
    fflow.AlgRatFunEvalFromCoeffs.  The argument `coeffs` must be
    either a list or tuple of coefficients (in the same order they
    will be in the input node) or a function that converts each
    coefficient to the correct index.
    '''
    return _cas.ToRatFunListFromCoeffs(coeffs, variables, functions)

def ToAnalyticSparseLSolve(params, eqs, variables):
    '''ToAnalyticSparseLSolve(params, eqs, variables) returns
    (non_zero_els, non_zero_coeffs) defined as the inputs required by
    fflow.AlgAnalyticSparseLSolve.

    '''
    return _cas.ToAnalyticSparseLSolve(params, eqs, variables)

def ToNumericSparseLSolve(eqs, variables):
    '''ToNumericSparseLSolve(eqs, variables) returns (non_zero_els,
    non_zero_coeffs) defined as the inputs required by
    fflow.AlgNumericSparseLSolve.

    '''
    return _cas.ToNumericSparseLSolve(eqs, variables)

def LSolveDict(graph,node,variables,graphout):
    '''LSolveDict(graph,node,variables,graphout) where node is a
    linear solver node of the specified graph and graphout is its
    output converted to SymEngine, returns a dictionary with the
    solution.  The keys of the dictionary are the dependent variables,
    i.e. those for which a solution was found.

    '''
    return _cas.LSolveDict(graph,node,variables,graphout)

def SparseSolve(eqs, variables,
                parameters=None,
                indep_vars_only=False, mark_and_sweep=True,
                sparse_output = True, only_non_homogeneous = False,
                start_mod=0, max_primes=0, max_deg=0, dbginfo=0, polymethod=0,
                n_threads=0, needed_vars=None):
    '''SparseSolve(eqs,variables) returns a dictionary with the
    solution of the linear system.

    '''
    return _cas.SparseSolve(eqs, variables,
                            parameters=parameters,
                            indep_vars_only=indep_vars_only,
                            mark_and_sweep=mark_and_sweep,
                            sparse_output=sparse_output,
                            only_non_homogeneous=only_non_homogeneous,
                            start_mod=start_mod, max_primes=max_primes,
                            max_deg=max_deg, dbginfo=dbginfo,
                            polymethod=polymethod,
                            n_threads=n_threads, needed_vars=needed_vars)

def ToAnalyticDenseLSolve(params, eqs, variables):
    '''Returns coeffs defined as the inputs required by
    fflow.AlgAnalyticDenseLSolve.'''
    return _cas.ToAnalyticDenseLSolve(params, eqs, variables)

def ToNumericDenseLSolve(eqs, variables):
    '''Returns coeffs defined as the inputs required by
    fflow.AlgNumericDenseLSolve.'''
    return _cas.ToNumericDenseLSolve(eqs, variables)

def DenseSolve(eqs, variables, parameters=None,
               indep_vars_only=False, only_non_homogeneous = False,
               start_mod=0, max_primes=0, max_deg=0, dbginfo=0, polymethod=0,
               n_threads=0, needed_vars=None):
    '''Returns a dictionary with the solution of the linear system.'''
    return _cas.DenseSolve(eqs, variables, parameters=parameters,
                           indep_vars_only=indep_vars_only,
                           only_non_homogeneous = only_non_homogeneous,
                           start_mod=start_mod, max_primes=max_primes,
                           max_deg=max_deg, dbginfo=dbginfo,
                           polymethod=polymethod,
                           n_threads=n_threads, needed_vars=needed_vars)

def FromLaurentOutput(graph,node,ccs,expvar):
    '''Convert the output of a Laurent expansion node, i.e. the
    coefficients ccs, into SymEngine.
    '''
    return _cas.FromLaurentOutput(graph,node,ccs,expvar)

def FromCoeffsAndExponents(coefficients,variables,exponents):
    '''Return a list of rational functions from a list of
    coefficients, variables and exponent data.'''
    return _cas.FromCoeffsAndExponents(coefficients,variables,exponents)

# Symengine changed how Dummy symbols are converted to strings at some
# point.  This definition of `_dummy_prefix` makes it compatible with
# both new and older versions.
_dummy_sym = 't'
_dummy_prefix = '_t' if str(_s.Dummy('t')) == '_t' else 't'

def AlgToExprEval(graph, in_node, expressions, variables):
    return _ff2symse_common.AlgToExprEval(_s, graph, in_node,
                                          expressions, variables,
                                          _dummy_sym, _dummy_prefix)
