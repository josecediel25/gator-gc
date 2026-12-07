"""Exception hierarchy. The CLI catches GatorError and prints a clean message."""


class GatorError(Exception):
    """Base class for every expected, user-reportable failure."""


class NoValidWindowsError(GatorError):
    """No genomic window contains all required proteins."""


class GenomeProcessingError(GatorError):
    """A genome / contig referenced by the databases could not be processed."""


class TooManyWindowsError(GatorError):
    """More distinct windows than --max-unique: the run stops before deduplication (windows are kept)."""


class ExternalToolError(GatorError):
    """diamond failed or is missing."""


class UnknownDomainError(GatorError):
    """A domtblout file contains an HMM name that is not in MODULE_TYPE."""
