// Development hook: with -DCOTERIE_TUNING, environment variables override defaults.
// Regular builds ignore the environment entirely.
#pragma once
#include <cstdlib>

inline void tune([[maybe_unused]] const char* name, [[maybe_unused]] double& value) {
#ifdef COTERIE_TUNING
    if (const char* e = std::getenv(name)) value = std::atof(e);
#endif
}
