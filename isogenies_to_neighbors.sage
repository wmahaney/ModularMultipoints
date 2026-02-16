"""
MIT License

Copyright (c) 2024 William Edward Mahaney, Travis William Morrison

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

import os 
import sys


"""
Main function
"""
def mixed_partials_symmetric(PHI, X, Y, max_u, max_v):
    """
    Compute all mixed partial derivatives PHI_{X^u Y^v} for 0<=u<=max_u, 0<=v<=max_v
    assuming PHI(X,Y) = PHI(Y,X).

    Returns: dict D with keys (u,v) and values d^{u+v}PHI/(dX^u dY^v).
    """
    R = PHI.parent()

    def swap_xy(expr):
        # Apply the variable swap (X<->Y) to an expression.
        return expr.subs({X: Y, Y: X})

    # Cache
    D = {}
    D[(0, 0)] = PHI

    # Fill by total order (dynamic programming)
    for s in range(0, max_u + max_v + 1):
        for u in range(0, min(max_u, s) + 1):
            v = s - u
            if v < 0 or v > max_v:
                continue
            if (u, v) in D:
                continue

            # If we already have the "transposed" derivative, use swap symmetry:
            # PHI_{X^uY^v}(X,Y) = PHI_{X^vY^u}(Y,X)
            if (v, u) in D:
                D[(u, v)] = swap_xy(D[(v, u)])
                continue

            # Otherwise compute from a neighbor (reusing earlier computations)
            # Prefer differentiating a previously computed derivative exactly once.
            if u > 0 and (u - 1, v) in D:
                D[(u, v)] = D[(u - 1, v)].derivative(X)
            elif v > 0 and (u, v - 1) in D:
                D[(u, v)] = D[(u, v - 1)].derivative(Y)
            else:
                # Should not happen if loops are correct, but keep a safe fallback.
                expr = PHI
                for _ in range(u):
                    expr = expr.derivative(X)
                for _ in range(v):
                    expr = expr.derivative(Y)
                D[(u, v)] = expr

    return D


def multipoint_isogeny(E, j2, l, mult=None, partials_dict = None):
    """
    Parameters
    ----------
    E  : An elliptic curve over k 
    j2 : Element of a finite field k
        The j-invariant of the second elliptic curve E2.
    l : int
        A prime integer coprime to the characteristic of the field
    mult : int or None
        Optional parameter that lets the user give the multiplicity of the root (j1, j2) in the modular polynomial Phi_l(X,Y).
        If None, the algorithm will compute the multiplicity itself.
    partials_dict: dict or None
        Optional parameter that lets the user input pre-computed partial derivatives of the lth modular polynomial Phi_l(X,Y).
        partials_dict[(u,v)] = Phi_{X^uY^v}

    Returns
    -------
    A list of all l-isogenies from E to elliptic curves with j-invariant j2, up to post-composition with automorphisms

    Raises
    ------
    ValueError
        If l is not prime or not coprime to the characteristic of the field.
        
        If Fq has characteristic 2 or 3.
        If j(E) or j2 is 0 or 1728, as this would cause division by zero later.
        
    """

    #k should be a number field, C, or a finite field. 
    k = E.base_ring()
    j2 = k(j2)
    p = k.characteristic()
    j1 = E.j_invariant()

    #error handling
    if p == 2 or p == 3:
        raise ValueError(f"Parameter p={p} must be a prime greater than 3.")
    
    if j1 == k(0) or j1 == k(1728) or j2 == k(0) or j2 == k(1728):
        #if j1, j2 = 0, 1728 then our algorithm doesn't work as we would encounter division by zero later
        raise ValueError(f"Parameters j1={j1}, j2={j2} can not be 0 or 1728")
    if not is_prime(l):
        #this algorithm should work fine if l is replaced with a composite n coprime to p. 
        raise ValueError(f"Parameter l={l} must be prime.")
    if p > 0: #don't need to check this if field is characteristic zero
        if gcd(l, p) != 1:
            #this algorithm only works for separable isogenies.
            raise ValueError(f"Parameter l={l} must be coprime to the characteristic p={p}.")
        if p < 2*l:
            raise ValueError('characteristic must be at least 2*degree')

        

    #proceed into main body 

    A=E.a4()
    B=E.a6() 
    R.<X,Y>=k[]
    Rt.<t>=k[]
    if partials_dict:
        Phi = R(partials_dict[(0, 0)])
    else:
        Phi= R(classical_modular_polynomial(l))
    if not mult:
        mult = Phi(X = j1).univariate_polynomial().valuation(Y.univariate_polynomial() - j2)
    if not partials_dict:
        partials_dict = mixed_partials_symmetric(Phi, X, Y, mult+1, mult+1)

    #parameters for sigma formula later
    mu1 = 18*B/A
    j1prime = mu1*j1 
    nu1 = mu1*j1/(1728-j1)


    #compute derivatives evaluated at (j1, j2)
    derivative_evals = {}
    #This can be sped up instantiated modular polynomials.
    derivative_evals = {}

    for u in range(mult+2):
        for v in range(u, mult+2):
            derivative_evals[(u, v)] = partials_dict[(u, v)](j1, j2)
            if u != v:
                derivative_evals[(v, u)] = partials_dict[(u, v)](j2, j1)



    #Compute fiber polynomial
    m = mult
    s = l*t

    fiber_poly = 0
    choose = 1      # binom(m,0)
    jpow   = 1      # j1prime^0

    for u in range(m+1):
        # Horner step gives: P = c_u + s*P, producing c_0*s^m + c_1*s^(m-1) + ... + c_m
        fiber_poly = fiber_poly * s + choose * jpow * derivative_evals[(u, m-u)]

        # update binomial and j-power for next u
        if u < m:
            choose = choose * (m - u) // (u + 1)
            jpow *= j1prime


    roots = [r[0] for r in fiber_poly.roots()] 
    isogenies=[]
    for r in roots:
        Atilde = ( -l^4 * r^2)/(48*j2*(j2-1728))
        Btilde = (-l^6 * r^3)/(864*j2^2*(j2-1728))
        model= [Atilde, Btilde]
        Etilde_r = EllipticCurve(k, model)
        fiber_function_multplus1 = 0
        # for u in range(0, mult+2):
        #     fiber_function_multplus1 += binomial(mult+1, u) * l^(mult+1-u) * j1prime^u * derivative_evals[(u, mult+1-u)] * r^(mult+1-u)
        m = mult
        s = l*r

        fiber_function_multplus1 = 0
        choose = 1      # binom(m+1, 0)
        jpow   = 1      # j1prime^0

        for u in range(m+2):   # 0..m+1
            # builds: sum_{u=0}^{m+1} binom(m+1,u) * j1prime^u * deriv(u, m+1-u) * s^(m+1-u)
            fiber_function_multplus1 = fiber_function_multplus1 * s + choose * jpow * derivative_evals[(u, m+1-u)]

            if u < m+1:
                choose = choose * ((m + 1) - u) // (u + 1)
                jpow *= j1prime

        #now we take the derivative of the fiber polynomial evaluated at our fixed model Atilde, Btilde
        fiber_poly_ddt = derivative(fiber_poly, t, 1); fiber_poly_ddt = fiber_poly_ddt(r)
        if fiber_poly_ddt == 0:
        #If we found a root corresponding to multiple models we need to abort now because our later sigma formula
            #will involve division by 0
            """
            In this case our formula for sigma fails.
            """
            continue
        #now compute the difference of logarithmic derivatives given by our formula
        m = mult
        num = 2 * fiber_function_multplus1
        den = r * (m + 1) * fiber_poly_ddt
        log_deriv_diff = num / den

        #now use Drew's formula to recover the absicca
        mu2 = r/j2; nu2 = r/(1728-j2) 
        # sigma formula of Sutherland from Steven Galbraith's ``Mathematics of Public Key Cryptography,''
        #Chapter 25, pg555 https://www.math.auckland.ac.nz/~sgal018/crypto-book/ch25.pdf
        sigma = l * (log_deriv_diff/2 + (nu1 - l*nu2)/4 + (l*mu2 - mu1)/3 )

        #now use Fast Elkies to compute the kernel polynomial
        kernel_poly = fast_elkies(E, Etilde_r, l, sigma)
        phi = EllipticCurveIsogeny(E, kernel_poly)
        isogenies.append(phi)
    #we will return the list of isogenies
    return isogenies

def isogenies_to_neighbors(E, l, neighbors = None, Phi = None):
    """Compute all l-isogenies to l-neighbors of E. 
    
    E: an elliptic curve
    l: an odd prime
    neighbors: either None or a list of j-invariants of curves l-isogenous to E.
    Phi: the lth modular polynomial
    Returns all l-isogenies of E (either all l+1 of them or a subset corresponding to the list of j-invariants in neighbors)"""
    if E.j_invariant() in (0, 1728):
        # our algorithms fail, use sage intrinsic, involves factoring division polynomial
        return E.isogenies_prime_degree(l)
    R.<X,Y> = PolynomialRing(E.base_ring())
    if not Phi:
        Phi = R(classical_modular_polynomial(l))
    else:
        Phi = R(Phi)
    if not neighbors:
        neighbors = Phi(X=E.j_invariant()).univariate_polynomial().roots()
    else:
        rts = Phi(X=E.j_invariant()).univariate_polynomial().roots()
        neighbors = [r for r in rts if r[0] in neighbors]
    if any(r in [rt[0] for rt in neighbors] for r in (0, 1728)):
        # our algorithms fail if codomain has j-invariant 0 or 1728
        return E.isogenies_prime_degree(l)
    max_mult = max([r[1] for r in neighbors])
    partials_dict = mixed_partials_symmetric(Phi, X, Y, max_mult + 1, max_mult + 1)
    isogenies = []
    for r in neighbors:
        isogenies.append(multipoint_isogeny(E, r[0], l, mult=r[1], partials_dict=partials_dict))
    return isogenies

"""
Fast Elkies Code
"""
def fast_elkies(E1, E2, l, sigma):
    """
    Compute the kernel polynomial of the unique normalized isogeny
    of degree ``l`` between ``E1`` and ``E2``.

    Both curves must be given in short Weierstrass form, and the
    characteristic must be either `0` or no smaller than `4l+4`.

    l must be odd.

    sigma is the sum of the x-coordinates of the affine points in the kernel. 

    ALGORITHM: [BMSS2006]_, algorithm *fastElkies*.

    EXAMPLES:: TODO

        sage: from sage.schemes.elliptic_curves.ell_curve_isogeny import compute_isogeny_bmss
        sage: E1 = EllipticCurve(GF(167), [153, 112])
        sage: E2 = EllipticCurve(GF(167), [56, 40])
        sage: compute_isogeny_bmss(E1, E2, 13)
        x^6 + 139*x^5 + 73*x^4 + 139*x^3 + 120*x^2 + 88*x
    """
    # Original author of this function: Rémy Oudompheng.
    # https://github.com/remyoudompheng/isogeny_weber/blob/64289127a337ac1bf258b711e02fea02b7df5275/isogeny_weber/isogenies.py#L272-L332
    # Released under the MIT license: https://github.com/remyoudompheng/isogeny_weber/blob/64289127a337ac1bf258b711e02fea02b7df5275/LICENSE
    # Slightly adjusted for inclusion in the Sage library.
    # Updated to run FastElkies rather than FastElkies' for odd ell. 
    if l % 2 == 0:
        raise ValueError('l must be odd')
    if E1.a1() or E1.a2() or E1.a3():
        raise ValueError('E1 must be a short Weierstrass curve')
    if E2.a1() or E2.a2() or E2.a3():
        raise ValueError('E2 must be a short Weierstrass curve')
    char = E1.base_ring().characteristic()
    if char != 0 and char < 2*l:
        raise ValueError('characteristic must be at least 2*degree')
    Rx, x = E1.base_ring()["x"].objgen()
    # Compute C = 1/(1 + Ax^4 + Bx^6) mod x^4l
    A, B = E1.a4(), E1.a6()
    C = (1 + A * x**4 + B * x**6).inverse_series_trunc(l)
    # Solve differential equation
    # The number of terms doubles at each iteration.
    # S'^2 = G(x,S) = (1 + A2 S^4 + B2 S^6) / (1 + Ax^4 + Bx^6)
    # S = x + O(x^2)
    A2, B2 = E2.a4(), E2.a6()
    S = x + (A2 - A) / 10 * x**5 + (B2 - B) / 14 * x**7
    sprec = 8
    while sprec < l + 1:
        assert sprec % 2 == 0
        sprec = min(sprec, (l + 1) //2)
        # s1 => s1 + x^k s2
        # 2 s1' s2' - dG/dS(x, s1) s2 = G(x, s1) - s1'2
        s1 = S
        ds1 = s1.derivative() 
        s1pows = [1, s1]
        while len(s1pows) < 7:
            s1pows.append(s1._mul_trunc_(s1pows[-1], 2 * sprec))
        GS = C * (1 + A2 * s1pows[4] + B2 * s1pows[6])
        dGS = C * (4 * A2 * s1pows[3] + 6 * B2 * s1pows[5])
        # s2' = (dGS / 2s1') s2 + (G(x, s1) - s1'2) / (2s1')
        denom = (2 * ds1).inverse_series_trunc(2 * sprec)
        a = dGS._mul_trunc_(denom, 2 * sprec)
        b = (GS - ds1**2)._mul_trunc_(denom, 2 * sprec)
        s2 = a.add_bigoh(2 * sprec).solve_linear_de(prec=2 * sprec, b=b, f0=0)
        S = s1 + Rx(s2)
        sprec = 2 * sprec
    # Reconstruct:
    # S = x * T(x^2)
    # Compute U = 1/T^2
    # Reconstruct N(1/x) / D(1/x) = U
    T = Rx([S[2 * i + 1] for i in range((l+1)//2)])
    U = T._mul_trunc_(T, (l+1)//2).inverse_series_trunc((l+1)//2)
    h = U.list()[1:]
    d = (l-1)//2
    q = [d, sigma / 2]
    for i in range(1,(l-1)//2):
        q.append(h[i]/(4*i+2) - (2*i-1)*A*q[i-1]/(2*i+1) - (2*i-2)*B*q[i-2]/(2*i+1))
        # q.append((h[i] - (4*i-2)*A*q[i-1] - (4*i-4)*B*q[i-2])/(4*i+2))
    g = Rx([0] + [-q[i] / i for i in range(1,d+1)])
    # g = (g.add_bigoh(d+1).exp().truncate(d+1)).reverse()
    # the above should work but seems to fail for larger degree isogenies.
    g = poly_exp(g, d+1).reverse()
    return g

def reciprocal(f, n):
    R = f.parent()
    h = R(f.coefficients()[0]^(-1))
    i = 1
    while i < n:
        i = 2*i
        h = (h*(2-f*h)).truncate(i)
    return h.truncate(n)

def poly_exp(f,n):
    R = f.parent()
    if f == 0:
        return R(1)
    g = R(1)
    i = 1
    while i < n:
        i = 2*i
        h = 1 + f - poly_log(g, i)
        g = g.multiplication_trunc(h, i)
    return g.truncate(n)


# Calculats the logarithm of f to n terms
#
# Inputs:
#     f: An element of F[x] satisfying f(0)=1, where F is the finite field of size p^2
#     n: A positive integer such that n < p
# Outputs:
#     log_f: The logarithm of f in F[[x]] truncated to n terms
#
# Runs in O(n M(log p) llog p + M(n log p))
#
# Source [2]
def poly_log(f, n):
    R = f.parent()
    x = R.gen()

    f_prime = f.derivative()
    a = reciprocal(f, n-1)
    log_f = f_prime.multiplication_trunc(a, n-1)
    log_f = log_f.integral()
    return log_f
