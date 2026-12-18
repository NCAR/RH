"""The version of the library that is loaded (Q-128): one version for the program and the library."""
from . import _capi


def version():
    """The version string of the library, "MAJOR.MINOR.PATCH" and, when the build knows it, " (<git describe>)"."""
    return _capi.lib().rh_version_string().decode()


def version_number():
    """The RH_VERSION the library was built with: MAJOR * 10000 + MINOR * 100 + PATCH."""
    return _capi.lib().rh_version()
