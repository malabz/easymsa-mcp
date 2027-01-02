"""Types shared by the SDK, CLI, portable skill runner, and EasyMSA HTTP v1 boundary."""

from __future__ import annotations

import inspect
import os
import re
import types
from functools import wraps
from typing import Any, Literal, Union, get_args, get_origin, get_type_hints

BackendChoice = Literal["auto", "easymsa_cloud", "local"]
Method = Literal[
    "auto",
    "supermuscle",
    "muscle5",
    "halign",
    "halign3",
    "halign4",
    "halign5",
    "fmalign2_mafft",
    "minipoa",
    "mafft",
    "muscle",
    "clustalo",
]
Pattern = Literal["local_then_global", "global_then_local"]
Stage = Literal["final", "initial", "refined"]
Preprocess = Literal["audit", "filter"]
Strictness = Literal["strict", "normal", "lenient"]
PATTERNS = {"local_then_global": "1", "global_then_local": "2"}
HALIGN_MSA_TOOLS = ("minipoa", "mafft", "clustalo")
HALIGN_INSERTION_MERGES = ("reference", "reference-guided", "msa", "external-msa")
_JOB_NAME_RE = re.compile(r"^[\w .()（）-]+$")


def validate_algorithm_params(method: str, params: dict, *, local: bool) -> None:
    """Check method-specific JSON values without coercing strings or booleans."""
    supported = {"thread"}
    modes = ()
    if method == "mafft":
        supported.update(("mode", "maxiterate", "reorder"))
        modes = ("auto", "fast", "localpair", "globalpair")
    elif method in ("supermuscle", "muscle5", "muscle"):
        supported.add("mode")
        modes = ("auto", "align", "super5")
        if local and method != "muscle":
            supported.update(("gpu", "gpu_device"))
    elif local and method in ("halign", "halign3", "halign4", "halign5"):
        supported.update(("msa_tool", "insertion_merge", "enable_wfa"))
    elif method == "realign_n":
        supported.clear()

    unknown = params.keys() - supported
    if unknown:
        raise ValueError(
            f"Unsupported parameters for {method}: {sorted(map(str, unknown))}. "
            f"Allowed fields are {sorted(supported)}."
        )
    if "thread" in params and (type(params["thread"]) is not int or params["thread"] < 1):
        raise ValueError("thread must be a positive integer.")
    if "mode" in params and params["mode"] not in modes:
        raise ValueError(f"Unsupported {method} mode. Choose one of {', '.join(modes)}.")
    if "maxiterate" in params and (
        type(params["maxiterate"]) is not int or not 0 <= params["maxiterate"] <= 1000
    ):
        raise ValueError("maxiterate must be an integer from 0 through 1000.")
    if "reorder" in params and not isinstance(params["reorder"], bool):
        raise ValueError("reorder must be a boolean.")
    if "gpu" in params and not isinstance(params["gpu"], bool):
        raise ValueError("gpu must be a boolean.")
    if "gpu_device" in params:
        device = params["gpu_device"]
        if type(device) is not int or device < 0:
            raise ValueError("gpu_device must be a nonnegative integer.")
        if params.get("gpu") is False:
            raise ValueError("gpu_device cannot be set when gpu is False.")
    if "msa_tool" in params and params["msa_tool"] not in HALIGN_MSA_TOOLS:
        raise ValueError(
            f"Unsupported HAlign-5 msa_tool. Choose one of {', '.join(HALIGN_MSA_TOOLS)}."
        )
    if "insertion_merge" in params and params["insertion_merge"] not in HALIGN_INSERTION_MERGES:
        raise ValueError(
            "Unsupported HAlign-5 insertion_merge. "
            f"Choose one of {', '.join(HALIGN_INSERTION_MERGES)}."
        )
    if "enable_wfa" in params and not isinstance(params["enable_wfa"], bool):
        raise ValueError("enable_wfa must be a boolean.")


_USE_PYDANTIC = False
if os.environ.get("EASYMSA_DISABLE_PYDANTIC") != "1":
    try:
        from pydantic import (
            BaseModel,
            ConfigDict,
            Field,
            JsonValue,
            PositiveInt,
            ValidationError,
            model_validator,
            validate_call,
        )

        _USE_PYDANTIC = True
    except ModuleNotFoundError:
        _USE_PYDANTIC = False


if _USE_PYDANTIC:

    class JobCredentials(BaseModel):
        """Minimal accepted response, also used to validate a saved handle."""

        jobId: str = Field(min_length=1)
        token: str = Field(min_length=1)
        createdAt: str | None = None
        expiresAt: str | None = None

    class CloudSubmission(BaseModel):
        model_config = ConfigDict(extra="forbid")
        job_name: str = Field(min_length=1, max_length=64, pattern=r"^[\w .()（）-]+$")
        algorithm: Literal["auto", "muscle5", "halign3", "fmalign2_mafft", "minipoa", "mafft"] = (
            "auto"
        )
        algorithm_params: dict[str, JsonValue] = Field(default_factory=dict)
        preprocess_mode: Preprocess = "audit"
        preprocess_strictness: Strictness = "normal"
        realign_enabled: bool = False
        realign_pattern: Pattern = "local_then_global"

        @model_validator(mode="after")
        def validate_fields(self) -> CloudSubmission:
            if ".." in self.job_name or self.job_name == ".":
                raise ValueError("A job name cannot be a path segment or contain consecutive dots.")
            if self.algorithm == "muscle5" and (
                self.realign_enabled or self.preprocess_mode != "audit"
            ):
                raise ValueError(
                    "Nucleotide filtering and ReAlign-N cannot be used with SuperMUSCLE."
                )
            validate_algorithm_params(self.algorithm, self.algorithm_params, local=False)
            return self

    class Distribution(BaseModel):
        min: float
        p25: float
        median: float
        mean: float
        p75: float
        max: float
        stdev: float

    class FastaInspectionReport(BaseModel):
        model_config = ConfigDict(extra="allow")
        n: int = Field(ge=0)
        alphabet: Literal["dna", "rna", "protein", "empty", "mixed_or_invalid"]
        mixed_t_u: bool = False
        lengths: Distribution
        duplicate_count: int
        empty_rows: int
        recommended_method: Method | None
        warnings: list[str]
        is_aligned_length_uniform: bool

    class AlignmentSummary(BaseModel):
        sequence_count: PositiveInt
        alignment_length: PositiveInt
        total_cells: PositiveInt
        overall_gap_fraction: float
        all_gap_columns: int
        gap_gt_50pct_columns: int
        fully_conserved_columns: int
        mean_conservation: float | None
        median_conservation: float | None
        mean_normalized_entropy: float | None
        median_normalized_entropy: float | None
        per_sequence_gap_summary: dict[str, float]
        per_sequence_mismatch_summary: dict[str, float]
        outlier_count: int
        outlier_sequences: list[dict[str, JsonValue]]

else:

    class ValidationError(ValueError):
        """Standard-library fallback matching Pydantic error reporting used by workflows."""

        def errors(self, **_kwargs: Any) -> list[dict[str, str]]:
            return [{"msg": str(self)}]

    def _matches_annotation(value: Any, annotation: Any) -> bool:
        if annotation is Any or annotation is inspect.Parameter.empty:
            return True
        if annotation is None or annotation is type(None):
            return value is None
        origin = get_origin(annotation)
        if origin is Literal:
            return any(
                value == option and type(value) is type(option) for option in get_args(annotation)
            )
        if origin in (Union, types.UnionType):
            return any(_matches_annotation(value, opt) for opt in get_args(annotation))
        if origin is dict or annotation is dict:
            return isinstance(value, dict)
        if origin is list or annotation is list:
            return isinstance(value, list)
        if annotation is bool:
            return isinstance(value, bool)
        if annotation is int:
            return type(value) is int
        if annotation is float:
            return isinstance(value, (int, float)) and not isinstance(value, bool)
        if annotation is str:
            return isinstance(value, str)
        return True

    def validate_call(fn):
        sig = inspect.signature(fn)
        hints = get_type_hints(fn)

        @wraps(fn)
        def wrapper(*args, **kwargs):
            try:
                bound = sig.bind(*args, **kwargs)
            except TypeError as exc:
                raise ValidationError(str(exc)) from exc
            bound.apply_defaults()
            for name, value in bound.arguments.items():
                expected = hints.get(name, inspect.Parameter.empty)
                if not _matches_annotation(value, expected):
                    raise ValidationError(f"Invalid value for '{name}': {value!r}")
            return fn(*args, **kwargs)

        return wrapper

    class JobCredentials:
        """Standard-library fallback for job credentials."""

        def __init__(
            self,
            *,
            jobId: str,
            token: str,
            createdAt: str | None = None,
            expiresAt: str | None = None,
            **_extra: Any,
        ) -> None:
            if not isinstance(jobId, str) or not jobId:
                raise ValidationError("jobId must be a non-empty string.")
            if not isinstance(token, str) or not token:
                raise ValidationError("token must be a non-empty string.")
            self.jobId = jobId
            self.token = token
            self.createdAt = createdAt
            self.expiresAt = expiresAt

        @classmethod
        def model_validate(cls, data: Any) -> JobCredentials:
            if not isinstance(data, dict):
                raise ValidationError("Expected a JSON object for job credentials.")
            return cls(**data)

        def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
            return {
                "jobId": self.jobId,
                "token": self.token,
                "createdAt": self.createdAt,
                "expiresAt": self.expiresAt,
            }

    class CloudSubmission:
        _ALLOWED_ALGOS = ("auto", "muscle5", "halign3", "fmalign2_mafft", "minipoa", "mafft")

        def __init__(
            self,
            *,
            job_name: str,
            algorithm: str = "auto",
            algorithm_params: dict[str, Any] | None = None,
            preprocess_mode: str = "audit",
            preprocess_strictness: str = "normal",
            realign_enabled: bool = False,
            realign_pattern: str = "local_then_global",
            **extra: Any,
        ) -> None:
            if extra:
                raise ValidationError(f"Extra inputs are not permitted: {sorted(extra)}")
            if (
                not isinstance(job_name, str)
                or not (1 <= len(job_name) <= 64)
                or not _JOB_NAME_RE.fullmatch(job_name)
            ):
                raise ValidationError("Invalid job_name.")
            if ".." in job_name or job_name == ".":
                raise ValidationError(
                    "A job name cannot be a path segment or contain consecutive dots."
                )
            if algorithm not in self._ALLOWED_ALGOS:
                raise ValidationError(f"Unsupported cloud algorithm: {algorithm!r}")
            if preprocess_mode not in get_args(Preprocess):
                raise ValidationError(f"Unsupported preprocess_mode: {preprocess_mode!r}")
            if preprocess_strictness not in get_args(Strictness):
                raise ValidationError(
                    f"Unsupported preprocess_strictness: {preprocess_strictness!r}"
                )
            if not isinstance(realign_enabled, bool):
                raise ValidationError("realign_enabled must be a boolean.")
            if realign_pattern not in get_args(Pattern):
                raise ValidationError(f"Unsupported realign_pattern: {realign_pattern!r}")
            params = dict(algorithm_params or {})
            if algorithm == "muscle5" and (realign_enabled or preprocess_mode != "audit"):
                raise ValidationError(
                    "Nucleotide filtering and ReAlign-N cannot be used with SuperMUSCLE."
                )
            validate_algorithm_params(algorithm, params, local=False)
            self.job_name = job_name
            self.algorithm = algorithm
            self.algorithm_params = params
            self.preprocess_mode = preprocess_mode
            self.preprocess_strictness = preprocess_strictness
            self.realign_enabled = realign_enabled
            self.realign_pattern = realign_pattern

        def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
            return {
                "job_name": self.job_name,
                "algorithm": self.algorithm,
                "algorithm_params": dict(self.algorithm_params),
                "preprocess_mode": self.preprocess_mode,
                "preprocess_strictness": self.preprocess_strictness,
                "realign_enabled": self.realign_enabled,
                "realign_pattern": self.realign_pattern,
            }

    class Distribution:
        def __init__(self, **data: Any) -> None:
            for key in ("min", "p25", "median", "mean", "p75", "max", "stdev"):
                setattr(self, key, float(data[key]))

    class FastaInspectionReport:
        def __init__(self, **data: Any) -> None:
            for key, value in data.items():
                setattr(self, key, value)
            self.n = int(data["n"])
            if self.n < 0:
                raise ValidationError("n must be non-negative.")
            self.alphabet = str(data["alphabet"])
            self.mixed_t_u = bool(data.get("mixed_t_u", False))
            lengths = data["lengths"]
            self.lengths = lengths if isinstance(lengths, Distribution) else Distribution(**lengths)
            self.duplicate_count = int(data["duplicate_count"])
            self.empty_rows = int(data["empty_rows"])
            self.recommended_method = data.get("recommended_method")
            self.warnings = list(data.get("warnings", []))
            self.is_aligned_length_uniform = bool(data["is_aligned_length_uniform"])

        @classmethod
        def model_validate(cls, data: Any) -> FastaInspectionReport:
            if not isinstance(data, dict):
                raise ValidationError("Expected a dict for FastaInspectionReport.")
            return cls(**data)

    class AlignmentSummary:
        _FIELDS = (
            "sequence_count",
            "alignment_length",
            "total_cells",
            "overall_gap_fraction",
            "all_gap_columns",
            "gap_gt_50pct_columns",
            "fully_conserved_columns",
            "mean_conservation",
            "median_conservation",
            "mean_normalized_entropy",
            "median_normalized_entropy",
            "per_sequence_gap_summary",
            "per_sequence_mismatch_summary",
            "outlier_count",
            "outlier_sequences",
        )

        def __init__(self, **data: Any) -> None:
            for key in ("sequence_count", "alignment_length", "total_cells"):
                if int(data[key]) < 1:
                    raise ValidationError(f"{key} must be positive.")
            self._payload = {key: data[key] for key in self._FIELDS}

        def model_dump(self, **_kwargs: Any) -> dict[str, Any]:
            return dict(self._payload)
