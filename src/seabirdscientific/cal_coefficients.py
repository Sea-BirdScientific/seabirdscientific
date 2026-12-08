"""Calibration coefficient dataclasses for data conversion."""

from abc import ABC
from dataclasses import dataclass


class CoefficientsBaseClass(ABC):
    """Base class for calibration coefficient dataclasses."""

    # TODO: add some functions to covnert to and from dicts


@dataclass
class TemperatureCoefficients(CoefficientsBaseClass):
    """
    :param a0: coefficient
    :param a1: coefficient
    :param a2: coefficient
    :param a3: coefficient
    """

    a0: float
    a1: float
    a2: float
    a3: float
    offset: float = 0


@dataclass
class TemperatureFrequencyCoefficients(CoefficientsBaseClass):
    """
    :param g: coefficient
    :param h: coefficient
    :param i: coefficient
    :param j: coefficient
    :param f0: coefficient
    """

    g: float
    h: float
    i: float
    j: float
    f0: float


@dataclass
class PressureCoefficients(CoefficientsBaseClass):
    """
    :param pa0: coefficient
    :param pa1: coefficient
    :param pa2: coefficient
    :param ptca0: coefficient
    :param ptca1: coefficient
    :param ptca2: coefficient
    :param ptcb0: coefficient
    :param ptcb1: coefficient
    :param ptcb2: coefficient
    :param ptempa0: coefficient
    :param ptempa1: coefficient
    :param ptempa2: coefficient
    :param offset: defaults to 0
    """

    pa0: float
    pa1: float
    pa2: float
    ptca0: float
    ptca1: float
    ptca2: float
    ptcb0: float
    ptcb1: float
    ptcb2: float
    ptempa0: float
    ptempa1: float
    ptempa2: float
    offset: float = 0


@dataclass
class PressureDigiquartzCoefficients(CoefficientsBaseClass):
    """
    :param c1: coefficient
    :param c2: coefficient
    :param c2: coefficient
    :param d1: coefficient
    :param d2: coefficient
    :param t1: coefficient
    :param t2: coefficient
    :param t3: coefficient
    :param t4: coefficient
    :param t5: coefficient
    :param ad590m: coefficient, defaults to 0.028927
    :param ad590b: coefficient, defaults to -41.1733
    :param slope: defaults to 1
    :param offset: defaults to 0
    """

    c1: float
    c2: float
    c3: float
    d1: float
    d2: float
    t1: float
    t2: float
    t3: float
    t4: float
    t5: float
    ad590m: float = 0.028927  # default value for SBE16plus V2 and SBE19plus V2
    ad590b: float = -41.1733  # default value for SBE16plus V2 and SBE19plus V2
    slope: float = 1
    offset: float = 0


@dataclass
class ConductivityCoefficients(CoefficientsBaseClass):
    """
    :param g: coefficient
    :param h: coefficient
    :param i: coefficient
    :param j: coefficient
    :param cpcor: compressibility coefficient
    :param ctcor: coefficient
    :param wbotc: bridge oscillator temperature coefficient see the
        37 Manual: https://www.seabird.com/asset-get.download.jsa?id=54627862348
    """

    g: float
    h: float
    i: float
    j: float
    cpcor: float
    ctcor: float
    wbotc: float


@dataclass
class ECOCoefficients:
    """
    :param slope: units/count for digital, units/V for analog
    :param offset: dark counts for digital, dark voltage for analog
    """

    slope: float
    offset: float


@dataclass
class Oxygen63Coefficients(CoefficientsBaseClass):
    """
    :param a0: coefficient
    :param a1: coefficient
    :param a2: coefficient
    :param b0: coefficient
    :param b1: coefficient
    :param c0: coefficient
    :param c1: coefficient
    :param c2: coefficient
    :param e: coefficient
    :param ta0: thermistor coefficient
    :param ta1: thermistor coefficient
    :param ta2: thermistor coefficient
    :param ta3: thermistor coefficient
    """

    a0: float
    a1: float
    a2: float
    b0: float
    b1: float
    c0: float
    c1: float
    c2: float
    e: float
    ta0: float
    ta1: float
    ta2: float
    ta3: float


@dataclass
class Oxygen43Coefficients(CoefficientsBaseClass):
    """
    :param soc: linear scaling coefficient
    :param v_offset: voltage at zero oxygen signal
    :param tau_20: sensor time constant tau(T,P) at 20 C, 1 atmosphere, 0 PSU;
        slope term in calculation of tau(T,P)
    :param a: coefficient
    :param b: coefficient
    :param c: coefficient
    :param e: coefficient
    :param d0: tau(T,P) coefficient
    :param d1: tau(T,P) coefficient
    :param d2: tau(T,P) coefficient
    :param h1: hysteresis correction coefficient
    :param h2: hysteresis correction coefficient
    :param h3: hysteresis correction coefficient
    """

    soc: float
    v_offset: float
    tau_20: float
    a: float
    b: float
    c: float
    e: float
    d0: float  # TODO: the sensor lists a d0 coefficient, but it doesn't seem to be used?
    d1: float
    d2: float
    h1: float
    h2: float
    h3: float


@dataclass
class PH18Coefficients(CoefficientsBaseClass):
    """
    :param slope: calibration slope
    :param offset: calibration offset
    """

    slope: float
    offset: float


@dataclass
class ORPCoefficients(CoefficientsBaseClass):
    """
    :param b: calibration offset voltage (B)
    :param m: calibration slope (M)
    :param offset: calibration offset in mV
    """

    b: float
    m: float
    offset: float


@dataclass
class PARCoefficients(CoefficientsBaseClass):
    """
    :param im: immersion coefficient
    :param a0: calibration slope
    :param a1: calibration offset
    :param multiplier: 1.0 for units of μmol photons/m2*s
    """

    im: float = 1.0
    a0: float = 1.0
    a1: float = 0
    multiplier: float = 1.0


@dataclass
class SPARCoefficients(CoefficientsBaseClass):
    """
    :param im: immersion coefficient
    :param a0: calibration slope
    :param a1: calibration offset
    :param conversion_factor: 1.0 for units of μmol photons/m2*s
    """

    im: float = 1.0
    a0: float = 1.0
    a1: float = 0
    conversion_factor: float = 1.0


@dataclass
class ISFETpHCoefficients(CoefficientsBaseClass):
    """
    :param k0: external K0 coefficient
    :param k2: external K2 coefficient
    :param k2f0: f(P) coefficient
    :param k2f1: f(P) coefficient
    :param k2f2: f(P) coefficient
    :param k2f3: f(P) coefficient
    :param f0: f(P) coefficient
    :param f1: f(P) coefficient
    :param f2: f(P) coefficient
    :param f3: f(P) coefficient
    :param f4: f(P) coefficient
    :param f5: f(P) coefficient
    :param f6: f(P) coefficient
    :param k2_poly_order: order of K2 pressure compensation calculation,
        defaults to 0
    :param fp_poly_order: order of pressure compensation calculation,
        defaults to 0
    """

    k0: float
    k2: float = 0
    k2f0: float = 0
    k2f1: float = 0
    k2f2: float = 0
    k2f3: float = 0
    f0: float = 0
    f1: float = 0
    f2: float = 0
    f3: float = 0
    f4: float = 0
    f5: float = 0
    f6: float = 0
    k2_poly_order: int = 0
    fp_poly_order: int = 0


@dataclass
class AltimeterCoefficients(CoefficientsBaseClass):
    """
    :param slope: coefficient
    :param offset: coefficient
    """

    slope: float
    offset: float


@dataclass
class CstarCoefficients(CoefficientsBaseClass):
    """
    :param m: slope coefficient
    :param b: offset coefficient
    """

    m: float
    b: float
    path_length: float


@dataclass
class CustomPolynomialCoefficients(CoefficientsBaseClass):
    """
    :param a0: coefficient
    :param a1: coefficient
    :param a2: coefficient
    :param a3: coefficient
    """

    a0: float
    a1: float
    a2: float
    a3: float


@dataclass
class CustomExponentialCoefficients(CoefficientsBaseClass):
    """
    :param scale_factor: scale factor coefficient
    :param exponential_factor: exponential factor coefficient
    """

    scale_factor: float
    exponential_factor: float
