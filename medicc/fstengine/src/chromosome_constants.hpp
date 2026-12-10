#pragma once
// The boundary tables of the bounds (bounds.hpp, chain_search.hpp) for this build's MAX_CN.
// chromosome_constants_<MAX_CN>.hpp are generated: tools/generate_chromosome_bound.py --max-cn <MAX_CN>
#include "types.hpp"
#if FSTENGINE_MAX_CN == 8
#include "chromosome_constants_8.hpp"
#else
#include "chromosome_constants_16.hpp"
#endif
