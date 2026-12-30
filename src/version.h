#pragma once

#include <cstring>

inline constexpr char MEGADOCK_VERSION[] = "4.2.0";

inline bool megadock_version_requested(int argc, char *const argv[])
{
    return argc == 2 && (std::strcmp(argv[1], "--version") == 0 ||
                         std::strcmp(argv[1], "-V") == 0);
}
