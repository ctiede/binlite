from setuptools import setup, find_packages

MAJOR = 2
MINOR = 0
PATCH = 0
VERSION = f"{MAJOR}.{MINOR}.{PATCH}.dev0"

NAME             = "binlite"
AUTHOR           = "Christopher Tiede, Edyn Davies, Daniel D'Orazio, and Paul Duffell"
AUTHOR_EMAIL     = "22056557+ctiede@users.noreply.github.com"
DESCRIPTION      = "Rapidly generate periodic lightcurves of accreting binaries"
LONG_DESCRIPTION = "Generate photometric variability templates for accreting \
                    binaries in coplanar gaseous disks, spanning mass ratios \
                    from 0.1 to 1.0 and orbital eccentricities up to 0.8. \
                    Includes prograde and retrograde equal-mass models and \
                    prograde unequal-mass models with optional external data."
GIT_URL = "https://github.com/nbia-gwastro/binlite"

# =============================================================================
def setup_package():
    metadata = dict(
        name = NAME,
        version = VERSION,
        author  = AUTHOR,
        maintainer = AUTHOR,
        author_email = AUTHOR_EMAIL,
        description  = DESCRIPTION,
        long_description = LONG_DESCRIPTION,
        include_package_data = True,
        packages = find_packages(),
        package_data = {"binlite": ["data/*.dat", "data/siwek2023/qevals.csv", "citations.bib"]},
        license = "MIT",
        platforms = ['Any'],
        url = GIT_URL,
        install_requires = ['numpy', 'scipy'],
    )
    setup(**metadata)

# =============================================================================
if __name__ == "__main__":
    # Build source and wheel distributions with:
    # >> python -m build
    setup_package()

