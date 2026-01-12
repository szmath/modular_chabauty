"""
===============================================================================
   Modular Chabauty Algorithm for Elliptic Moduli Problems (Modular Curves)
===============================================================================

This script provides an implementation of the Modular Chabauty method introduced 
in the paper "Modular Chabauty: Effective Computation of S-Integral Points on Elliptic Moduli Problems", 
specialized to modular curves \(Y_1(N)\). 

Given parameters:
    - An integer \( N \), the level parameter.
    - A finite set of primes \( S \), containing all prime factors of \( N \),

the algorithm computes the set of \( S \)-integral points on the modular curve 
\( Y_1(N) \), provided that the maximal conductor computed (see 
"compute_max_conductor(N, S)") lies within the conductor range supported by the 
Cremona elliptic curve database.

The algorithm proceeds via the two main steps outlined in the paper:
    1. Effective Shafarevich Step: Enumerates all rational elliptic curves with 
       good reduction outside \( S \) (leveraging the Modularity Theorem and Cremona's tables).
    2. Fibre Computation Step: Counts the number of \( S \)-integral points on each fibre 
       of the Modular Period Map, using a moduli-theoretic interpretation.

Important Note:
---------------
The default SageMath installation includes a limited Cremona database (conductor 
range up to 10,000). For computations requiring a conductor range up to 500,000, 
the extended Cremona database must be manually installed. See comments within 
"compute_max_conductor(N, S)" for additional instructions.

Author: Sa'ar Zehavi
Date: 30/04/2025
Link to Paper: [ARXIV LINK]

===============================================================================
"""


import time
from sage.all import *
from sympy import factorint

MAX_POSSIBLE_CONDUCTOR =  CremonaDatabase().conductor_range()[1]

def level_primes_in_S(N, S):
    """
    Checks if all prime factors of N are in the given set S.
    
    Parameters:
        N (int): The number to factor.
        S (set): A set of allowed primes.
    
    Returns:
        bool: True if all prime factors of N are in S, False otherwise.
    """
    factors = {p for p, _ in factor(N)}  # Extract prime bases as a set
    return factors.issubset(S)

def compute_max_conductor(N, S):
    """
    Computes max_conductor, referred to as N(S) in the paper. It is an integer with the property that every rational elliptic curve
    with good reduction outside S has conductor dividing N(S).
    N(S) is defined as prod p^2 for each p in S with adjustment for 2,3.
    
    Parameters:
        N (int): The level parameter.
        S (set): A set of primes.
    
    Returns:
        int: The computed max conductor if valid, otherwise raises an error.
    """
    # Step 1: Check if all prime factos of N are in S
    if not level_primes_in_S(N, S):
        raise ValueError(f"Invalid data: {N} contains primes outside {S}")
    
    
    # Step 2: Compute max conductor
    max_conductor = 1
    for p in S:
        if p == 2:
            max_conductor = max_conductor*8
        if p == 3:
            max_conductor = max_conductor*3
        max_conductor = max_conductor*p*p
    
    # Step 2: Verify that max conductor does not exceed Cremona's Table.
    """
    Note that Sage originally supports Cremona's mini database with MAX_POSSIBLE_CONDUCTOR = 9999.
    To obtain Cremona's larger database, with MAX_POSSIBLE_CONDUCTOR = 499999, one needs to manually install Cremona's larger database,
    which may be found along with highly non-informative instructions in Sage's documentation.
    
    A better hint may be found in the method titled "_init_from_ftpdata" in the file cremona.py inside your sage/databases directory.
    """
    if not (max_conductor <= MAX_POSSIBLE_CONDUCTOR):
        raise ValueError(f"Conductor Overflow: {max_conductor} >= {MAX_POSSIBLE_CONDUCTOR}")
    return max_conductor

def Effective_Shafarevich_Step(max_conductor):
    """
    Lists the Q-isomorphism classes of all elliptic curves with conductor dividing max_conductor.
    
    Parameters:
        max_conductor (int): The maximal conductor computed in "compute_max_conductor(N, S)".
    
    Returns:
        ell_curves (list): A list of tuples (d, conductor_d_list), with d dividing max_conductor,
        and conductor_d_list consisting of representatives of all Q-isomorphism classes of elliptic curves of conductor d.
    """
    # Compute the divisors of max_conductor
    divisors_list = divisors(max_conductor)
    
    ell_curves = []
    c = CremonaDatabase()
    for d in divisors_list:
        conductor_d_curves = c.allcurves(Integer(d))
        #if len(conductor_d_curves) > 0:
            #print(f"There are {len(conductor_d_curves)} curves of conductor {d}")
        if conductor_d_curves:  # Only append if the list is non-empty
            ell_curves.append((d, conductor_d_curves))
    return ell_curves



def Fibre_Computation_Step(N, curve_list):
    """
    Effectively computing the number of S-integral points in the fibre of the Modular Period Map above each 
    elliptic curve computed in the Effective Shafarevich Step.
    Parameters:
        N: the level parameter.
        curve_list (list of tuples): A list of (d, conductor_d_curves) pairs,
                                     where d is a conductor value (INT), and conductor_d_curves is a list of all Q-isomorphism
                                     classes of elliptic curves of conductor d.
    
    Returns:
        N_torsion_data (list): A list of tuples (d, count) of the number of exact order N torsion points on elliptic curves of conductor d.
        total_N_torsion (INT): The cardinality of Y_1(N)(Z[1/S])
    """
    N_torsion_data = []
    total_N_torsion = 0
    for d, conductor_d_curves in curve_list:
        N_torsion = 0
        for curve in conductor_d_curves:
            N_torsion = N_torsion + count_exact_N_torsion(N, conductor_d_curves[curve][0])
        total_N_torsion = total_N_torsion + N_torsion
        N_torsion_data.append((d, N_torsion))
    return N_torsion_data, total_N_torsion

def count_exact_N_torsion(N, curve):
    """
    counts the exact order N rational torsion of our given elliptic curve.
    
    Parameters:
        N (int): The order of the rational torsion points we seek.
        curve (EllipticCurve): The elliptic curve.
        
    Returns:
        count (int): Number of exact order N torsion.
    """
    E = EllipticCurve(curve)
    torsion = E.torsion_subgroup()
    
    count = 0
    for P in torsion:
        if P.order() == N:
            count = count + 1
    return count


# Example usage:
N = 4


S = {2,3}

try:
    curve_list = Effective_Shafarevich_Step(compute_max_conductor(N, S))
    start_time = time.time()
    N_torsion_data, total_N_torsion = Fibre_Computation_Step(N, curve_list)
    total_time = time.time() - start_time
    print(f"N={N}, S={S}, T={total_time}, #PTS={total_N_torsion}")
except ValueError as e:
    print(e)