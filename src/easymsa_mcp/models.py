"""Types shared by the SDK, CLI, and EasyMSA HTTP v1 boundary."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, JsonValue, PositiveInt, model_validator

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


class JobCredentials(BaseModel):
    """Minimal accepted response, also used to validate a saved handle."""

    jobId: str = Field(min_length=1)
    token: str = Field(min_length=1)
    createdAt: str | None = None
    expiresAt: str | None = None


class CloudSubmission(BaseModel):
    model_config = ConfigDict(extra="forbid")
    job_name: str = Field(min_length=1, max_length=64, pattern=r"^[\w .()（）-]+$")
    algorithm: Literal["auto", "muscle5", "halign3", "fmalign2_mafft", "minipoa", "mafft"] = "auto"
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
            raise ValueError("Nucleotide filtering and ReAlign-N cannot be used with SuperMUSCLE.")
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
