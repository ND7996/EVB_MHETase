"""Compatibility wrapper around `evbopenmm.input_reader.system_reader`."""

from evbopenmm.input_reader.system_reader import (  # type: ignore  # noqa: F401
    EVBState,
    read_evb_pdbs,
    read_pdb_state,
)

__all__ = ["EVBState", "read_evb_pdbs", "read_pdb_state"]
