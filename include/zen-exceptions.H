# ifndef BACK_PVT_ZEN_EXCEPTIONS_H
# define BACK_PVT_ZEN_EXCEPTIONS_H

# include <aleph-exceptions.H>

# define DEFINE_ZEN_EXCEPTION(name, msg) DEFINE_ALEPH_EXCEPTION(name, msg)
# define ZENTHROW(type, msg) ALEPHTHROW(type, msg)

# endif // BACK_PVT_ZEN_EXCEPTIONS_H
