"""
Public Python API for AlkCalc.
"""


# ==============================================================================
# Imports
# ==============================================================================

from ._core import (
        _enlsj_core,
        _StateCore,
        _fnlsj_eval_core,
        _rp_core,
        _rdip_core,
        _CGCore,
        _SpinorUncoupledBasis,
        _SpinorCoupledBasis,
        _tau_core,
        _fitof_core,
)
from dataclasses import dataclass
from numpy import sqrt, array, float64
from numpy.typing import NDArray


# ==============================================================================
# Dataclasses
# ==============================================================================

@dataclass(slots=True, frozen=True)
class State:
    """
    Container for state data.

    This dataclass represents the metadata associated with a computed
    radial eigenstate for a given set of quantum numbers. It provides a
    lightweight, immutable snapshot of the state returned by the underlying C
    implementation.

    Attributes
    ----------
    n : int
        Principal quantum number.
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2.
    k : int
        Order of B-splines.
    Nks : int
        Total number of knots on which the B-splines are defined.
    N : int
        Number of knots without multiplicities.
    Nbs : int
        Number of B-splines.
    t : NDArray[float64]
        Knots. This is a numpy array which contains the knots ti, i = 0, ...,
        Nks - 1, in the interval [0, tmax] with t[0] = 0 and t[Nks - 1] = tmax.
        Here, tmax is the maximally considered radius rmax = tmax * aB, where aB
        is Bohr's radius.
    h : NDArray[float64]
        Step sizes. This is a numpy array of length N - 1 with entries h[i] =
        t[d + i] - t[d + i - 1], i = 1, ..., N - 1. Here, d = k - 1 is the
        degree of the B-splines.
    fnlsj : NDArray[float64]
        Values of the radial eigenstate. This is a numpy array which contains
        the coefficients fi, i = 0, ..., Nbs - 1, representing the radial
        eigenstate. The boundary coefficients f[0] and f[Nbs - 1] are set to
        zero in order to enforce the boundary conditions fnlsj(0) = fnlsj(tmax)
        = 0.

    Notes
    -----
    The total wave-function is defined as the product of the angular spinor and
    the radial eigenstate Rnlsj. This dataclass represents Rnlsj in terms of
    fnlsj(t) = sqrt(aB) * r * Rnlsj(r), where t = r / aB, with Bohr's radius aB.
    Note that fnlsj is dimensionless, because the dimension of Rnlsj is
    1 / sqrt(aB)**3.
    """
    n: int
    l: int
    j: float
    k: int
    Nks: int
    N: int
    Nbs: int
    t: NDArray[float64]
    h: NDArray[float64]
    fnlsj: NDArray[float64]

@dataclass
class CG:
    """
    Container for Clebsch-Gordan coefficient.

    This dataclass represents the metadata associated with a Clebsch-Gordan
    coefficient. It provides a lightweight, immutable snapshot of the
    Clebsch-Gordan coefficient returned by the underlying C implementation.

    Attributes
    ----------
    sign : int
        Sign of the Clebsch-Gordan coefficient (see notes below).
    numerator : int
        Numerator of the Clebsch-Gordan coefficient (see notes below).
    denominator : int
        Denominator of the Clebsch-Gordan coefficient (see notes below).

    Notes
    -----
    The Clebsch-Gordan coefficient is returned in three parts: its s, its
    numerator, and its denominator. This allows to obtain it analytically, not
    just as a floating-point number. Explicitly, the Clebsch-Gordan coefficient
    C can be computed in the following way:

        C = s * sqrt(numerator / denominator) .

    The Clebsch-Gordan determines the change of basis between the states
    |j1,m1>|j2,m2> and |j,mj>. The Condon-Shortley phase convention is applied,
    that is, the Clebsch-Gordan coefficient with mj = j1 + j2 is chosen
    positive.
    """
    sign: int
    numerator: int
    denominator: int

@dataclass
class Spinor:
    """
    Container for spinor data.

    The spinor is represented in the basis (|u>, |d>), where |u> and |d> are the
    spin-1/2 eigenstates with spin +1 / 2 and -1 / 2, respectively.

    Attributes
    ----------
    u: float
        Component of spinor associated with +1 / 2.
    d: float
        Component of spinor associated with -1 / 2.
    """
    u: complex
    d: complex


# ==============================================================================
# Public Functions
# ==============================================================================

def energy(species: str, n: int, l: int, j: float) -> float:
    """
    Eigenenergy of fine-structure state.

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    n : int
        Principal quantum number.
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2.

    Returns
    -------
    float
        Eigenenergy corresponding to the quantum numbers n, l, s = 1 / 2, and j
        in units of Hartree.
    """
    species_ascii = species.encode("ascii")
    return _enlsj_core(species_ascii, n, l, j)

def state(species: str, n: int, l: int, j: float, result: str = "f") -> State:
    """
    Radial eigenstate.

    The total wave-function is defined as the product of the angular spinor and
    the radial eigenstate Rnlsj. This function returns the state
    fnlsj(t) = sqrt(aB) * r * Rnlsj(r) , where t = r / aB with Bohr's radius aB.
    Note that fnlsj is dimensionless, because the dimension of Rnlsj is
    1 / aB**(3 / 2).

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    n : int
        Principal quantum number.
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2.
    result : str, optional
        Character for deciding if discretisation data is returned. If it is
        `"f"` (full), the full result is returned. If result is `"p"` (partial),
        the discretisation data is not returned. In the latter case, the arrays
        `t` and `h` are empty (see documentation of the dataclass: State).

    Returns
    -------
    State
        Radial eigenstate.
    """
    species_ascii = species.encode("ascii")
    result_ascii = result.encode("ascii")
    core = _StateCore(species_ascii, n, l, j, result_ascii)
    core.t.flags.writeable = False
    return State(
            n=core.n,
            l=core.l,
            j=core.j,
            k=core.k,
            Nks=core.Nks,
            N=core.N,
            Nbs=core.Nbs,
            t=core.t,
            h=core.h,
            fnlsj=core.fnlsj,
    )

def state_eval(
        species: str,
        n: int,
        l: int,
        j: float,
        tevals: NDArray[float64]
) -> NDArray[float64]:
    """
    Evaluate radial eigenfunction fnlsj

    Function to evaluate the radial eigenfunction fnlsj at the points specified
    in the array `tevals`. The array `tevals` is not overwritten by the functon
    call.

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    n : int
        Principal quantum number.
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2.
    tevals : NDArray[float64]
        Array with points t in [0, `tmax`] at which to evaluate `fnlsj`. This
        array must have shape `(*,)`.

    Returns
    -------
    NDArray[float64]
        Array containing the values `fnlsj(t)` for each `t` in `tevals`.
    """
    assert tevals.ndim == 1, print(f"Expected shape (*,0), not {tevals.shape}")
    species_ascii = species.encode("ascii")
    ltevals = tevals.shape[0]
    ftevals = array(tevals, dtype=float64, copy=True)
    _fnlsj_eval_core(species_ascii, n, l, j, ftevals, ltevals)
    return ftevals

def radial_matrix_element(
        species: str,
        nb: int,
        lb: int,
        jb: float,
        p: float,
        nk: int,
        lk: int,
        jk: float,
) -> float:
    """
    Radial matrix element.

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    nb : int
        Principal quantum number of bra.
    lb : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of bra.
    jb : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of bra.
    p : float
        Power of radius operator. When `p` is zero, the overlap between the
        radial eigenstates is calculated.
    nk : int
        Principal quantum number of ket.
    lk : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of ket.
    jk : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of ket.

    Returns
    -------
    float
        Radial matrix element <R', r**p R> of power `p` in units of Bohr's
        radius to the power `p`. Here, R' and R are the radial eigenstates (bra
        and ket) with the associated quantum numbers (`nb`, `lb`, `jb`) and
        (`nk`, `lk`, `jk`).
    """
    species_ascii = species.encode("ascii")
    return _rp_core(species_ascii, nb, lb, jb, p, nk, lk, jk)

def radial_dipole_matrix_element(
        species: str,
        nb: int,
        lb: int,
        jb: float,
        nk: int,
        lk: int,
        jk: float,
) -> float:
    """
    Radial dipole matrix element.

    This is the radial dipole matrix element of the atom or ion. It includes a
    correction from the fact that the valence electron induces a dipole moment
    in the effective nucleus (see theory/theory.pdf for details) and thereby
    changes the overall dipole moment. If the entry `RCD` in
    interface/species.dat is less than or equal to zero, the correction is
    switched off and the result equals that of `radial_matrix_element` with `p`
    set to unity.

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    nb : int
        Principal quantum number of bra.
    lb : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of bra.
    jb : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of bra.
    nk : int
        Principal quantum number of ket.
    lk : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of ket.
    jk : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of ket.

    Returns
    -------
    float
        Radial dipole matrix element <R', r * gd(r) R> in units of Bohr's
        radius. Here, R' and R are the radial eigenstates (bra and ket) with the
        associated quantum numbers (`nb`, `lb`, `jb`) and (`nk`, `lk`, `jk`) and
        the function gd accounts for the (induced) dipole moment of the
        effective nucleus (see theory/theory.pdf for details).
    """
    species_ascii = species.encode("ascii")
    return _rdip_core(species_ascii, nb, lb, jb, nk, lk, jk)

def clebsch_gordan_coefficient(
        j1: float,
        m1: float,
        j2: float,
        m2: float,
        j: float,
        mj: float,
        result: str = "analytic",
) -> CG:
    """
    Clebsch-Gordan coefficient.

    Parameters
    ----------
    float : j1
        Angular momentum quantum number of first factor.
    float : m1
        Magnetic quantum number of first factor.
    float : j2
        Angular momentum quantum number of second factor.
    float : m2
        Magnetic quantum number of second factor.
    float : j
        Total angular momentum quantum number.
    float : mj
        Total magnetic quantum number.
    result : str
        If `result` is `"analytic"`, an instance of the dataclass `CG` is
        returned and the Clebsch-Gordan coefficient is returned analytically. If
        `result` is `"numeric"` the Clebsch-Gordan coefficient is returned as a
        real number.

    Returns
    -------
    CG, float
        Clebsch-Gordan coefficient for coupling j1 and j2 to obtain j.
    """
    core = _CGCore(j1, m1, j2, m2, j, mj)
    cg = CG(
          sign=core.sign,
          numerator=core.numerator,
          denominator=core.denominator,
    )
    if result is None or result == "analytic":
        return cg
    elif result == "numeric":
        return cg.sign * sqrt(cg.numerator / cg.denominator)
    else:
        raise ValueError(
                "Invalid value for `result`. Expected `\"analytic\"` or "
                "`\"numeric\"`."
        )

def spinor_uncoupled_basis(
        l: int,
        ml: int,
        ms: float,
        theta: float,
        phi: float,
) -> Spinor:
    """
    Spinor associated to an uncoupled basis state.

    Parameters
    ----------
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    ml : int
        Magnetic quantum number of obital angular momentum.
    ms : float
        Magnetic quantum number of electron spin.
    theta : float
        Polar angle (Zenitwinkel) in the range [0, pi].
    phi : float
        Azimuthal angle (Azimut) in the range [0, 2 * pi].

    Returns
    -------
    Spinor
        Spinor associated to an uncoupled basis state. It is computed as
        follows:

            [ Ylml, 0 ] if `ms` is +1 / 2 (up) ,

            [ 0, Ylml ] if `ms` is -1 / 2 (down) .

        Here, Ylml is a spherical harmonic including the Condon-Shortley phase.
    """
    core = _SpinorUncoupledBasis(l, ml, ms, theta, phi)
    return Spinor(
            u=core.u,
            d=core.d,
    )

def spinor_coupled_basis(
        l: int,
        j: float,
        mj: float,
        theta: float,
        phi: float,
) -> Spinor:
    """
    Spinor associated to a coupled basis (fine-structure) state.

    Parameters
    ----------
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number.
    mj : float
        Total magnetic quantum number.
    theta : float
        Polar angle (Zenitwinkel) in the range [0, pi].
    phi : float
        Azimuthal angle (Azimut) in the range [0, 2 * pi].

    Returns
    -------
    Spinor
        Spinor associated to a coupled basis (fine-structure) state. It is
        computed as follows:

            [ C(l, mj - 1 / 2, 1 / 2, +1 / 2, j, mj) * Ylmj - 1 / 2,
              C(l, mj + 1 / 2, 1 / 2, -1 / 2, j, mj) * Ylmj + 1 / 2 ] .

        Here, Ylml is a spherical harmonic and C(j1, m1, j2, m2, j, mj) is the
        Clebsch-Gordan coefficient which couples j1 and j2 to yield j. For both
        the Condon-Shortley phase convention is applied.
    """
    core = _SpinorCoupledBasis(l, j, mj, theta, phi)
    return Spinor(
            u=core.u,
            d=core.d,
    )

def oscillator_strength(
        species: str,
        ni: int,
        li: int,
        ji: float,
        nf: int,
        lf: int,
        jf: float,
) -> float:
    """
    Oscillator strength between fine-structure states.

    Parameters
    ----------
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    ni : int
        Principal quantum number of initial state.
    li : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of initial
        state.
    ji : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of
        final state.
    nf : int
        Principal quantum number of initial state.
    lf : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1 of final
        state.
    jf : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2 of
        final state.

    Returns
    -------
    float
        Oscillator strength between the fine-structure states associated to the
        initial and final state with quantum numbers (ni, li, ji) and (nf, lf,
        jf), respectively. Note that this result is obtained after summation
        over mjf. Because of this, the oscillator strength is the same for all
        mji. Therefore, mji is not an argument here.
    """
    species_ascii = species.encode("ascii")
    return _fitof_core(species_ascii, ni, li, ji, nf, lf, jf)

def lifetime(
    T: float,
    species: str,
    n: int,
    dn: int,
    l: int,
    j: float,
) -> float:
    """
    Lifetime of fine-structure state.

    Parameters
    ----------
    T : float
        Temperature of black-body excitation spectrum in Kelvin.
    species : str
        String to specify atom/ion species, e.g., 1H for Hydrogen, or 88SR+ for
        the 88Sr+ ion.
    n : int
        Principal quantum number.
    dn : int
        At finite temperature, decay also takes place to states with higher
        energy. The number `dn` specifies how many states, with energy above the
        requested one, are taken into account for calculating the lifetime. For
        instance, if `dn` is 5, decay up to (and including) states with n+5 is
        considered.
    l : int
        Orbital angular momentum quantum number l = 0, 1, ..., n - 1.
    j : float
        Total angular momentum quantum number j = |l - 1 / 2|, l + 1 / 2.

    Returns
    -------
    float
        Lifetime of the fine-structure state with quantum numbers n, l, s = 1 /
        2, and j in nanoseconds.
    """
    species_ascii = species.encode("ascii")
    return _tau_core(T, species_ascii, n, dn, l, j)
