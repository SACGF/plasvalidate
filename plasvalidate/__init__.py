"""PlasValidate - the plasmid clone-validation portal.

The web/product layer on top of the ``validation_engine`` pipeline: a user
uploads a sequencing run, the portal fans each barcode out to pipeline workers as an
isolated job, and returns one polished validation report per sample. Users see only
the runs they uploaded.

This package is the *portal*; ``validation_engine`` is the *engine* it drives.
"""

from validation_engine import __version__ as __version__   # one source of truth
