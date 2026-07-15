"""PlasValidate - the per-client plasmid clone-validation portal.

The web/product layer on top of the ``validation_engine`` pipeline: operators
upload a sequencing run, the portal fans each barcode out to pipeline workers as an
isolated job, and clients receive a polished validation report for only their own
sample(s).

This package is the *portal*; ``validation_engine`` is the *engine* it drives.
"""

__version__ = "0.1.0"
