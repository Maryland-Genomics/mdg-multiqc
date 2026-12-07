import argparse
import logging
import re
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import MDG_Run_Parser
import MultiQC_Config_Generator
from MDG_Run_Parser import PLATFORMS, Runinfo

log = logging.getLogger("wrapper_multiqc")

# Finished reports are copied here, under a folder named after the run ID, and served from QA_URL
QA_DIR = Path("/local/sequence/illumina/processing/QA")
QA_URL = "http://gedren.igs.umaryland.edu/illumina/QA"
JIRA_LINK_SCRIPT = Path("/autofs/projects-t2/grc/llm/src/jira_append_description_link.py")


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run MultiQC and generate MDG tables/images")
    parser.add_argument("-i", "--input", required=True, type=Path, help="Path to run folder")
    parser.add_argument("-p", "--project", required=True, help="Project which MultiQC will interpret")
    parser.add_argument(
        "-u",
        "--unaligned",
        help="Only use this Unaligned folder (Illumina only). By default every Unaligned folder containing the project is used",
    )
    parser.add_argument(
        "-c",
        "--cell",
        help="Only use this cell folder, e.g. 1_A01 (PacBio only). By default every cell containing the project is used",
    )
    parser.add_argument(
        "-a",
        "--analysis",
        type=Path,
        help="File listing analysis files to include, one per line as SOURCE_PATH,DEST_NAME. "
        "Files are copied to PA_Logs/mdg-reports/<PROJECT>/analysis_data",
    )
    parser.add_argument(
        "-nr", "--noregen", action="store_true", help="Don't regenerate parsed files and MultiQC config"
    )
    parser.add_argument("-nm", "--nomultiqc", action="store_true", help="Don't run MultiQC")
    parser.add_argument(
        "-j",
        "--jira",
        action="store_true",
        help="After the report is published, add a link to it to the end of the description of the Jira "
        "issue named in PA_Logs/jira.info (skipped if the link is already there)",
    )
    parser.add_argument("--debug", action="store_true", help="Show the full traceback when the script fails")
    return parser.parse_args()


def check_project(runinfo: Runinfo, project: str) -> None:
    """Raise if the project is not listed in the run's PA_Logs/runinfo.json."""
    projects = runinfo["run"]["projects"]["value"]
    log.info("Projects in run: %s", projects)
    if project not in projects:
        raise ValueError(f"{project} is not a valid project for this run folder (found: {', '.join(projects)})")


def read_analysis_list(list_file: Path) -> list[tuple[Path, str]]:
    """
    Parse the analysis list file: one SOURCE_PATH,DEST_NAME per line.
    Blank lines and lines starting with # are ignored. Every line is validated
    before anything is copied, so a bad list never leaves a half-copied folder.
    """
    if not list_file.is_file():
        raise FileNotFoundError(f"Analysis list file not found: {list_file}")

    entries: list[tuple[Path, str]] = []
    seen: dict[str, int] = {}
    for line_no, raw in enumerate(list_file.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        where = f"{list_file} line {line_no}"
        # Split on the last comma so a comma inside the source path still works
        if "," not in line:
            raise ValueError(f"{where}: expected SOURCE_PATH,DEST_NAME but found no comma: {line}")
        source_str, dest_name = (part.strip() for part in line.rsplit(",", 1))
        if not source_str or not dest_name:
            raise ValueError(f"{where}: source path and destination name must both be set: {line}")
        if "/" in dest_name or dest_name in (".", ".."):
            raise ValueError(f"{where}: destination name must be a plain file name, not a path: {dest_name}")
        if dest_name in seen:
            raise ValueError(f"{where}: destination name {dest_name} already used on line {seen[dest_name]}")
        source = Path(source_str)
        if not source.is_file():
            raise FileNotFoundError(f"{where}: source file not found: {source}")
        seen[dest_name] = line_no
        entries.append((source, dest_name))

    if not entries:
        raise ValueError(f"Analysis list file {list_file} has no entries")
    return entries


def copy_analysis_files(entries: list[tuple[Path, str]], analysis_dir: Path) -> None:
    """Replace analysis_dir with fresh copies of the listed files, so it always matches the list."""
    if analysis_dir.exists():
        shutil.rmtree(analysis_dir)
    analysis_dir.mkdir(parents=True)
    for source, dest_name in entries:
        log.info("Copying %s -> %s", source, analysis_dir / dest_name)
        shutil.copy2(source, analysis_dir / dest_name)


def run_multiqc(search_dirs: list[Path], config_file: Path, outdir: Path, run_id: str, project: str) -> Path:
    """Run MultiQC and return the path of the HTML report it wrote."""
    if shutil.which("multiqc") is None:
        raise FileNotFoundError("multiqc not found on PATH; activate the MultiQC environment first")
    if not config_file.is_file():
        raise FileNotFoundError(f"MultiQC config not found: {config_file} (run without --noregen to generate it)")
    missing = [str(d) for d in search_dirs if not d.is_dir()]
    if missing:
        raise FileNotFoundError(f"MultiQC input folders not found (run without --noregen?): {', '.join(missing)}")
    report_name = f"{run_id}_{project}_report"
    cmd = [
        "multiqc",
        *(str(d) for d in search_dirs),
        "--config",
        str(config_file),
        "--outdir",
        str(outdir),
        "-n",
        report_name,
        "--flat",
        "--export",
        "--force",
    ]
    log.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)
    report = outdir / f"{report_name}.html"
    if not report.is_file():
        raise FileNotFoundError(f"MultiQC finished but the report was not found: {report}")
    return report


def publish_report(report: Path, run_id: str) -> str:
    """Copy the report to the web-served QA folder for the run and return its URL."""
    if not QA_DIR.is_dir():
        raise FileNotFoundError(f"QA folder not found: {QA_DIR}")
    run_qa_dir = QA_DIR / run_id
    run_qa_dir.mkdir(exist_ok=True)
    log.info("Copying %s -> %s", report, run_qa_dir / report.name)
    shutil.copy2(report, run_qa_dir / report.name)
    return f"{QA_URL}/{run_id}/{report.name}"


def read_jira_issue(run_path: Path) -> str:
    """Return the Jira issue key stored in the run's PA_Logs/jira.info."""
    jira_file = run_path / "PA_Logs" / "jira.info"
    if not jira_file.is_file():
        raise FileNotFoundError(f"Jira info file not found: {jira_file}")
    issue = jira_file.read_text(encoding="utf-8").strip()
    if not re.fullmatch(r"[A-Z][A-Z0-9]+-\d+", issue):
        raise ValueError(f"{jira_file} must contain only a Jira issue key like GRC-1234, found: {issue!r}")
    return issue


def add_jira_link(issue: str, url: str, label: str) -> None:
    """Append the report link to the Jira issue description (the helper skips it if already there)."""
    if not JIRA_LINK_SCRIPT.is_file():
        raise FileNotFoundError(f"Jira helper script not found: {JIRA_LINK_SCRIPT}")
    cmd = [str(JIRA_LINK_SCRIPT), "--issue", issue, "--url", url, "--label", label]
    log.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main(args: argparse.Namespace) -> None:
    run_path: Path = args.input.resolve()
    project: str = args.project

    if not run_path.is_dir():
        raise NotADirectoryError(run_path)
    # Read the issue key up front so a missing or bad jira.info fails before any work is done
    jira_issue = None
    if args.jira:
        if args.nomultiqc:
            raise ValueError("--jira needs a report to link to, so it can't be used with --nomultiqc")
        jira_issue = read_jira_issue(run_path)

    runinfo = MDG_Run_Parser.load_runinfo(run_path)
    check_project(runinfo, project)

    platform_name = runinfo["run"]["platform"]["value"]
    if platform_name not in PLATFORMS:
        raise ValueError(f"Unsupported sequencing platform '{platform_name}' for {run_path}")
    platform = PLATFORMS[platform_name]

    outdir = run_path / "PA_Logs" / "mdg-reports" / project

    # Unaligned folders (Illumina) or cells (PacBio); each gets its own {outdir}/{folder}_data
    for other in PLATFORMS.values():
        if other is not platform and getattr(args, other.folder_option):
            raise ValueError(f"--{other.folder_option} only applies to {other.display_name} runs")
    folders = platform.find_folders(run_path, runinfo, project, getattr(args, platform.folder_option))

    search_dirs = [MDG_Run_Parser.get_run_data_dir(outdir)]
    for folder in folders:
        search_dirs.extend(platform.module_search_dirs(run_path, project, folder))
        search_dirs.append(MDG_Run_Parser.get_folder_data_dir(outdir, folder))

    # Analysis files are copied whenever --analysis is given (even with --noregen), and a
    # previously copied analysis_data folder is still included when --analysis is omitted
    analysis_dir = outdir / "analysis_data"
    if args.analysis:
        copy_analysis_files(read_analysis_list(args.analysis), analysis_dir)
    if analysis_dir.is_dir():
        search_dirs.append(analysis_dir)

    config_file = MultiQC_Config_Generator.get_config_path(outdir, project)
    if not args.noregen:
        outdir.mkdir(parents=True, exist_ok=True)
        parsed = MDG_Run_Parser.parse(run_path, project, platform_name, folders, outdir)
        config_file = MultiQC_Config_Generator.generate_config(project, platform_name, parsed, outdir)

    if not args.nomultiqc:
        run_id = runinfo["run"]["run_id"]["value"]
        report = run_multiqc(search_dirs, config_file, outdir, run_id, project)
        url = publish_report(report, run_id)
        log.info("Report available at %s", url)
        if jira_issue:
            add_jira_link(jira_issue, url, report.name)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    cli_args = get_args()
    try:
        main(cli_args)
    except Exception as e:
        # One readable line by default; --debug shows where it failed
        if cli_args.debug:
            log.exception("Report generation failed")
        else:
            log.error(
                "Report generation failed: %s: %s (rerun with --debug for the full traceback)", type(e).__name__, e
            )
        sys.exit(1)
