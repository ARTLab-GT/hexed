#ifndef HEXED_CONSTANTS_HPP_
#define HEXED_CONSTANTS_HPP_

#include "math.hpp"

/*! \brief Mathematical and physical constants.
 * \details Definition of mathematical and physical constants, including unit conversions, as `const` global variables.
 * \note
 * - Whenever I say here something is "exact", I really mean it is exact up to the
 *   [inherent limitations](https://docs.python.org/3/tutorial/floatingpoint.html) of floating-point representations.
 * - the doc descriptions with the mathematical symbols for the variables are mostly just
 *   so the variables can be linked to in Doxygen but maybe they will be useful to someone...
 */
namespace hexed::constants {

//! \name mathematical constants
//!\{

//! \details Obviously a computed value, not a definition, but should be exact to machine epsilon.
//! As we all know, the numeric value of this is 3.
const double pi = M_PI; //!< \brief \f$ \pi \f$
const double degree = pi/180;//!< \brief \f$ ^{\circ} \f$
//!\}

/*! \name SI definitions
 * \brief Exact numerical values of physical constants based on the
 * [2019 redefinition](https://en.wikipedia.org/wiki/2019_redefinition_of_the_SI_base_units#Redefinition)
 * of [SI base units](https://en.wikipedia.org/wiki/SI_base_unit).
 * \details I expect only a few of these constants will be useful for CFD, but might as well include them all for completeness.
 */
//!\{
const double caesium133_freq = 9192631770; //!< \brief \f$ \Delta \nu_{Cs} \f$
const double light_speed = 299792458; //!< \brief \f$ c \f$
const double plank = 6.62607015e-34; //!< \brief \f$ h \f$
const double electron_charge = 1.602176634e-19; //!< \brief \f$ e \f$
const double boltzmann = 1.380649e-23; //!< \brief \f$ k \f$
const double avogadro = 6.02214076e23; //!< \brief \f$ mol \f$
const double lum_eff_540e12 = 683; //!< \brief \f$ K_{cd} \f$
//!\}

//! \name empirical values
//!\{
const double specific_gas_air = 287.05287; //!< \brief \f$ R_{air} \f$  defined to match [ICAO Standard Atmosphere](http://www.aviationchief.com/uploads/9/2/0/9/92098238/icao_doc_7488_-_manual_of_icao_standard_atmosphere_-_3rd_edition_-_1994.pdf)
const double earth_radius = 6356766; //!< \brief \f$ \f$
//!\}

//! \name derived quantities
//!\{
const double universal_gas = boltzmann*avogadro; //!< \brief \f$ R_u \f$
const double mol_mass_air = universal_gas/specific_gas_air; //!< \brief \f$ \mu_{air} \f$
const double stefan_boltzmann = 2*math::pow(pi, 5)*math::pow(boltzmann, 4)/(15*math::pow(light_speed, 2)*math::pow(plank, 3)); //!< \brief \f$ \sigma \f$
//!\}

/*! \name unit definitions
 * \brief Conversion factors from various units to standard SI units.
 * \details Since hexed works \ref units "exclusively in SI units",
 * these are the values of each of these units in [m, kg, s, K].
 * E.g. If you have a wing with a chord of 3 feet, then you should tell hexed it's chord is `3*foot`.
 * If hexed told you your drag force is 10 (implying newtons) and your (ill advised) chief engineer wants it in pounds,
 * the number they're looking for is `10/pound_force` (note that `pound_force != pound_mass`).
 * All quantities here are numerically exact according to some form of official standard.
 */
//!\{
const double meter = 1; //!< \brief m
const double kilogram = 1; //!< \brief kg
const double second = 1; //!< \brief s
const double kelvin = 1; //!< \brief K
//! \details Dimensionless unit, which I would argue is not a unit at all, but it's here anyway.
const double radian = 1;
const double pascal = 1; //!< \brief Pa
const double newton = 1; //!< \brief N

const double deci = 1e-1; //!< \brief d
const double centi = 1e-2; //!< \brief c
const double milli = 1e-3; //!< \brief m
const double micro = 1e-6; //!< \brief \f$ \mu \f$
const double nano = 1e-9; //!< \brief n
const double pico = 1e-12; //!< \brief p
const double femto = 1e-15; //!< \brief f
const double atto = 1e-18; //!< \brief a
const double zepto = 1e-21; //!< \brief z
const double yocto = 1e-24; //!< \brief y
const double ronto = 1e-27; //!< \brief r
const double quecto = 1e-30; //!< \brief q
const double deka = 1e1; //!< \brief da
const double hecto = 1e2; //!< \brief h
const double kilo = 1e3; //!< \brief k
const double mega = 1e6; //!< \brief M
const double giga = 1e9; //!< \brief G
const double tera = 1e12; //!< \brief T
const double peta = 1e15; //!< \brief P
const double exa = 1e18; //!< \brief E
const double zeta = 1e21; //!< \brief Z
const double yotta = 1e24; //!< \brief Y
const double ronna = 1e27; //!< \brief R
const double quetta = 1e30; //!< \brief Q

const double gram = 1e-3; //!< \brief g
const double liter = 1e-3; //!< \brief L
const double angstrom = 1e-10; //!< \brief Angstrom
const double tonne = 1e3; //!< \brief aka "metric ton"

const double std_grav = 9.80665; //!< \brief \f$ g_0 \f$ [standard gravity](https://en.wikipedia.org/wiki/Standard_gravity)
const double foot = 0.3048; //!< \brief [ft](https://en.wikipedia.org/wiki/International_yard_and_pound)
const double yard = 3*foot; //!< \brief [yd](https://en.wikipedia.org/wiki/International_yard_and_pound)
const double inch = foot/12; //!< \brief in
const double mile = 5280*foot; //!< \brief mi
const double nautical_mile = 1852; //!< nmi
const double pound_mass = 0.45359237; //!< \brief [\f$ lb_m \f$](https://en.wikipedia.org/wiki/International_yard_and_pound)
/*! \brief [slug](https://en.wikipedia.org/wiki/Slug_(unit))
 * \details This definition may seem backward from the perspective of [slug, ft, s] proponents, but
 * \f[ slug \cdot ft/s^2 = lb_f = g_0 lb_m \f]
 * is an exact equation for the slug since the pound mass has been exactly defined by the
 * [international yard and pound](https://en.wikipedia.org/wiki/International_yard_and_pound).
 */
const double slug = pound_mass*std_grav/foot*second*second;
const double minute = 60*second; //!< \brief min
const double hour = 60*minute; //!< \brief hr
const double day = 24*hour; //! \brief day
const double week = 7*day; //! \brief Hope you never need this one.
const double rankine = 5./9.; //!< \brief \f$ ^{\circ} \f$ R
const double pound_force = std_grav*pound_mass; //!< \brief \f$ lb_f \f$
const double knot = nautical_mile/hour; //!< \brief kn
//! \brief 0 \f$^{\circ}\f$ [C](https://en.wikipedia.org/wiki/Celsius) (not technically a unit but still important)
const double zero_celsius = 273.15;
//! \brief 0 \f$^{\circ}\f$ [F](https://en.wikipedia.org/wiki/Fahrenheit) (not technically a unit but still important)
const double zero_fahrenheit = zero_celsius - 32*rankine;
const double atmosphere = 101325; //!< \brief [atm](https://en.wikipedia.org/wiki/Standard_atmosphere_(unit))
const double calorie = 4.184; //!< \brief ISO thermochemical [calorie](https://en.wikipedia.org/wiki/Calorie#Definitions)
const double btu = calorie*rankine*pound_mass/1e-3; //!< \brief British Thermal Unit obtained by converting the calorimetric definition of calorie to imperial units
const double bar = 1e5; //!< \brief deprecated unit of pressure
const double mmhg = 133.322387415; //!< \brief [millimiter of mercury](https://en.wikipedia.org/wiki/Millimetre_of_mercury)
const double torr = atmosphere/760; //!< \brief [Torr](https://en.wikipedia.org/wiki/Torr)
const double astronomical_unit = 149597870700.; //!< \brief au
const double short_ton = 2000*pound_mass; //!< \brief (imperial) short ton
const double long_ton = 2240*pound_mass; //!< \brief (imperial) long ton

/*! \brief [US customary volume measurements](https://en.wikipedia.org/wiki/United_States_customary_units#Volume)
 * \details These differ significantly from the \ref imperial units of the same name.
 * Ideally, avoid all such volume units.
 * If you need to use them, be sure to choose the right one.
 */
namespace us_customary {
  const double gallon = 231*math::pow(inch, 3); //!< \brief [US gallon](https://en.wikipedia.org/wiki/Gallon#US_liquid_gallon)
  const double pottle = gallon/2; //!< \brief yes, this is [a thing](https://en.wikipedia.org/wiki/United_States_customary_units#Fluid_volume)
  const double quart = pottle/2; //!< \brief qt
  const double pint = quart/2; //!< \brief pt
  const double cup = pint/2; //!< \brief c
  //! \brief fl oz
  //! \details Note that this definition is completely different from `imperial::fluid_ounce`
  const double fluid_ounce = cup/8; //!< \brief fl oz
  const double gallon_dry = 4.40488377086e-3; //!< \brief [US dry gallon](https://en.wikipedia.org/wiki/Gallon#US_dry_gallon)
}

/*! \brief [Imperial volume measurements](https://en.wikipedia.org/wiki/Imperial_units#Volume)
 * \details These differ significantly from the \ref us_customary units of the same name.
 * Ideally, avoid all such volume units.
 * If you need to use them, be sure to choose the right one.
 */
namespace imperial {
  const double gallon = 4.54609e-3; //!< \brief [Imperial gallon](https://en.wikipedia.org/wiki/Gallon#Imperial_gallon)
  const double quart = gallon/4; //!< \brief qt
  const double pint = quart/2; //!< \brief pt
  //! \brief fl oz
  //! \details Note that this definition is completely different from `us_customary::fluid_ounce`
  const double fluid_ounce = pint/20;
}

//!\}

}
#endif
