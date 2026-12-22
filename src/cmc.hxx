#ifndef CMC_HXX
#define CMC_HXX

/* Include the configuration macros describing the linkage status to other libraries */
#include "cmc_config.h"

namespace cmc
{
/* The minimum initializes no components besides cmc.
 * The default initialization additionally initializes SC, t8code, and MPI if available. */
constexpr bool kMinimumInitialization = false;
constexpr bool kDefaultInitialization = true;

void CmcInitialize(const bool initialization = kDefaultInitialization);

void CmcFinalize();

}

#endif /* CMC_HXX */
