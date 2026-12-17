import copy
import importlib.metadata
import logging
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import MDG_Run_Parser
import yaml
from MDG_Run_Parser import ParseResult, Platform, PlotImage

log = logging.getLogger(__name__)

# MultiQC reads at most this many bytes of a log file, and lines of an Iso-Seq cluster CSV
LARGE_FILE_LIMIT = 50_000_000_000

# Seconds MultiQC may spend saving the *_plots/ images (wrapper_multiqc runs it with --export).
# Projects with many samples have a Top Hits table image per sample, more than the default 60s allows.
EXPORT_PLOTS_TIMEOUT = 600

# Shown after the MultiQC version, as "{version}/cite{citation}"
MULTIQC_CITATION = (
    "Philip Ewels, Måns Magnusson, Sverker Lundin, Max Käller, MultiQC: summarize analysis "
    "results for multiple tools and samples in a single report, Bioinformatics, Volume 32, Issue 19, "
    "October 2016, Pages 3047–3048, https://doi.org/10.1093/bioinformatics/btw354"
)

# The Iso-Seq reports don't include the Iso-Seq version. Update this when Iso-Seq is upgraded.
ISOSEQ_VERSION = "1.0"


@dataclass(frozen=True)
class Section:
    """
    One custom content report section. Its custom_data entry, search pattern and report
    order are all derived from this.
    """

    id: str
    title: str
    parent_id: str | None = None
    parent_name: str | None = None
    # Shown under the parent's header
    parent_description: str | None = None
    # Shown under the section's own header. Needs parent_name, or MultiQC may also show it under
    # the parent's header.
    description: str | None = None
    # File name pattern MultiQC finds the section's data with; heading sections have none
    fn: str | None = None
    file_format: str | None = None
    order: int | None = None

    def custom_data(self) -> dict[str, Any]:
        entry: dict[str, Any] = {"section_name": self.title}
        if self.fn is None:
            # A heading with no data of its own. MultiQC drops an html section with empty data,
            # so it gets an empty paragraph.
            entry.update({"description": "", "plot_type": "html", "data": "<p></p>"})
        if self.file_format:
            entry["file_format"] = self.file_format
        if self.parent_id:
            entry["parent_id"] = self.parent_id
        if self.parent_name:
            entry["parent_name"] = self.parent_name
        if self.parent_description:
            entry["parent_description"] = self.parent_description
        if self.description:
            entry["description"] = self.description
        return entry


FIXED_SECTIONS = [
    Section("mdg_processing_and_qc", "Primary Analysis"),
    # Groups the QC modules under Primary Analysis (base.html nests them)
    Section("mdg_qc", "QC"),
    Section("secondary_analysis", "Secondary Analysis"),
    Section("sequencing_results", "Sequencing Results"),
    Section(
        "sequencing_info",
        "Run Setup",
        "sequencing_results",
        "Sequencing Results",
        fn=MDG_Run_Parser.SEQUENCING_INFO_FILE,
        file_format="tsv",
    ),
    Section(
        "flow_cell_metrics",
        "Flow Cell Metrics",
        "sequencing_results",
        "Sequencing Results",
        fn=MDG_Run_Parser.FLOWCELL_METRICS_FILE,
    ),
    Section(
        "sample_info",
        "Sample Information",
        "work_order_info",
        "Work Order Information",
        fn=MDG_Run_Parser.SAMPLE_INFO_FILE,
        file_format="tsv",
    ),
    Section(
        "read_stats",
        "Read Stats",
        "sequencing_results",
        "Sequencing Results",
        description="Raw and trim read data included.",
        fn=MDG_Run_Parser.ILLUMINA_READ_STATS_FILE,
    ),
    Section(
        "megablast_qc",
        "Top Hits",
        "megablast_qc_parent",
        "Top Hits",
        parent_description="Click a row to view that sample's full QC results.",
        fn=MDG_Run_Parser.ALL_TOPHITS_FILE,
        file_format="tsv",
    ),
    Section(
        "work_order_submission",
        "Submission Details",
        "work_order_info",
        fn=MDG_Run_Parser.WORK_ORDER_FILE,
        file_format="tsv",
    ),
    Section(
        "polymerase_rs",
        "Polymerase Read Stats",
        "sequencing_results",
        "Sequencing Results",
        fn=MDG_Run_Parser.POLYMERASE_STATS_FILE,
        file_format="tsv",
    ),
    Section(
        "hifi_rs",
        "HiFi Read Stats",
        "sequencing_results",
        "Sequencing Results",
        fn=MDG_Run_Parser.HIFI_STATS_FILE,
        file_format="tsv",
    ),
]

# Placement of fixed sections relative to each other
FIXED_SECTION_ORDER = {
    "work_order_submission": {"before": "sample_info"},
    "sample_info": {"after": "work_order_submission"},
    # Sequencing Results: Run Setup, then Flow Cell Metrics (Illumina), then the read stats tables
    "sequencing_info": {"order": 10},
    "flow_cell_metrics": {"order": 20},
    "read_stats": {"order": 30},
    "polymerase_rs": {"order": 30},
    "hifi_rs": {"order": 40},
}

# The MultiQC modules that report Illumina demultiplexing and read trimming. Each is shown under a
# tool-neutral name and anchor, so switching tools (e.g. to bclconvert) only means changing the
# module name here and the plot IDs below; base.html finds the modules by these names and anchors.
DEMULTIPLEXING_MODULE = "bcl2fastq"
DEMULTIPLEXING_DISPLAY = {
    "name": "Demultiplexing",
    "anchor": "demultiplexing",
    "info": "Demultiplexes data and converts BCL files to FASTQ files for downstream analysis.",
    "href": [],
}
# If a report has more than one of these, MultiQC numbers the later anchors (trimming-1, ...)
TRIMMING_MODULES = ["cutadapt", "trimmomatic"]
TRIMMING_DISPLAY = {
    "name": "Trimming",
    "anchor": "trimming",
    "info": "Trims adapters and low quality bases from the reads.",
    "href": [],
    "doi": [],
}
# Plot and table titles that name the tool, by plot ID
TOOL_NEUTRAL_PLOT_TITLES = {
    "bcl2fastq_lane_counts": {"title": "Demultiplexing: Clusters by lane"},
    "bcl2fastq_sample_counts": {"title": "Demultiplexing: Clusters by sample"},
    "bcl2fastq-lane-stats-table": {"title": "Demultiplexing Lane Statistics"},
    "trimmomatic_plot": {"title": "Trimming: Surviving Reads"},
    "cutadapt_filtered_reads_plot": {"title": "Trimming: Filtered Reads"},
    "cutadapt_trimmed_sequences_plot_default": {"title": "Trimming: Lengths of Trimmed Sequences"},
    "cutadapt_trimmed_sequences_plot_5": {"title": "Trimming: Lengths of Trimmed Sequences (5' end)"},
    "cutadapt_trimmed_sequences_plot_3": {"title": "Trimming: Lengths of Trimmed Sequences (3' end)"},
}


def get_config_path(outdir: Path, project: str) -> Path:
    return outdir / f"multiqc_config_{project}.yaml"


def generate_config(project: str, platform_name: str, parsed: ParseResult, outdir: Path) -> Path:
    """
    Write the MultiQC config for the files MDG_Run_Parser.parse() wrote (parsed is what it
    returned), and return its path
    """
    platform = MDG_Run_Parser.PLATFORMS[platform_name]
    sections = [
        *FIXED_SECTIONS,
        *get_tophits_sections(parsed.tophits_specimens),
        *get_plot_sections(parsed.plots),
    ]
    config_data = {
        "title": f"MDG {platform.display_name} Run Report",
        "subtitle": f"MDG Project ID: {project}",
        "max_table_rows": 2000,
        "log_filesize_limit": LARGE_FILE_LIMIT,
        "show_analysis_paths": False,
        "show_analysis_time": False,
        "skip_generalstats": True,
        "custom_css_files": ["assets/mdg_theme.css"],
        "template_dark_mode": False,
        "custom_favicon": "assets/md-genomics-2.png",
        "ignore_images": False,
        "export_plot_formats": ["png"],
        "export_plots_timeout": EXPORT_PLOTS_TIMEOUT,
        "thousandsSep_format": ",",
        "table_cond_formatting_rules": {
            "all_columns": {
                "green": [{"s_eq": "green"}],
                "yellow": [{"s_eq": "yellow"}],
                "red": [{"s_eq": "red"}],
            }
        },
        "table_cond_formatting_colours": [{"green": "#4CAF50"}, {"yellow": "#FFC107"}, {"red": "#F44336"}],
        "custom_data": {section.id: section.custom_data() for section in sections},
        "sp": get_search_patterns(sections),
        "report_section_order": get_report_section_order(sections),
        "custom_content": {
            "order": [
                "work_order_info",
                "sequencing_results",
                "sequencing_plots",
                "mdg_processing_and_qc",
                "mdg_qc",
                "megablast_qc_parent",
                "secondary_analysis",
            ]
        },
        "module_order": [
            {DEMULTIPLEXING_MODULE: DEMULTIPLEXING_DISPLAY},
            "fastqc",
            # Separate copies: MultiQC renumbers a repeated anchor in place, and a shared dict
            # would be written as one YAML alias
            *({module: copy.deepcopy(TRIMMING_DISPLAY)} for module in TRIMMING_MODULES),
            "cellranger",
            "spaceranger",
            "isoseq",
        ],
        "custom_plot_config": TOOL_NEUTRAL_PLOT_TITLES,
        # The custom anchor is prefixed to the demultiplexing module's section anchors
        "remove_sections": [
            f"{DEMULTIPLEXING_DISPLAY['anchor']}_undetermined_by_lane",
            "fastqc_per_base_sequence_content",
        ],
        "software_versions": get_software_versions(platform, parsed),
    }
    config_path = get_config_path(outdir, project)
    with open(config_path, "w", encoding="utf-8") as fout:
        yaml.dump(config_data, fout, sort_keys=False, allow_unicode=True)
    return config_path


def get_tophits_sections(tophits_specimens: list[str]) -> list[Section]:
    """
    One section per {specimen}_tophits_{n}.csv top species table
    """
    return [
        Section(
            f"top_hits_{n}",
            specimen_name,
            parent_id="megablast_qc_parent",
            fn=f"*{MDG_Run_Parser.tophits_table_suffix(n)}",
            order=(n + 1) * 10,
        )
        for n, specimen_name in enumerate(tophits_specimens)
    ]


def get_plot_sections(plots: list[PlotImage]) -> list[Section]:
    """
    One Sequencing Plots section per copied plot image
    """
    return [
        Section(
            plot.section_id, plot.title, "sequencing_plots", "Sequencing Plots", fn=plot.file_name, order=(n + 1) * 10
        )
        for n, plot in enumerate(plots)
    ]


def get_search_patterns(sections: list[Section]) -> dict[str, dict[str, Any]]:
    sp: dict[str, dict[str, Any]] = {section.id: {"fn": section.fn} for section in sections if section.fn}
    # Iso-Seq cluster reports can be far larger than MultiQC reads by default
    sp["isoseq/cluster-csv"] = {"num_lines": LARGE_FILE_LIMIT, "max_filesize": LARGE_FILE_LIMIT}
    return sp


def get_report_section_order(sections: list[Section]) -> dict[str, dict[str, Any]]:
    order: dict[str, dict[str, Any]] = dict(FIXED_SECTION_ORDER)
    order.update({section.id: {"order": section.order} for section in sections if section.order is not None})
    return order


def get_software_versions(platform: Platform, parsed: ParseResult) -> dict[str, str | list[str]]:
    software_versions: dict[str, str | list[str]] = {"MultiQC": f"{get_multiqc_version()}/cite{MULTIQC_CITATION}"}
    software_versions.update(parsed.software_versions)
    software_versions.update(platform.fixed_software_versions)
    if parsed.isoseq:
        software_versions["Iso-Seq"] = ISOSEQ_VERSION
    return software_versions


def get_multiqc_version() -> str:
    """
    Version of the multiqc command wrapper_multiqc runs, or of the installed multiqc package
    if the command isn't on PATH (e.g. when only generating files with --nomultiqc)
    """
    if shutil.which("multiqc"):
        output = subprocess.run(["multiqc", "--version"], capture_output=True, text=True, check=True).stdout
        match = re.search(r"version (\S+)", output)
        if match is None:
            raise ValueError(f"Unexpected 'multiqc --version' output: {output.strip()!r}")
        return match[1]
    try:
        return importlib.metadata.version("multiqc")
    except importlib.metadata.PackageNotFoundError:
        raise FileNotFoundError(
            "multiqc not found on PATH or installed; activate the MultiQC environment first"
        ) from None
