# SPDX-License-Identifier: MIT
# SPDX-FileCopyrightText: 2023 Mikkel Schubert <mikkelsch@gmail.com>
"""Implements nodes for calling PALEOMIX commands.

Each node is equivalent to a particular command:
    $ paleomix [...]
"""

from __future__ import annotations

import os
from collections.abc import Iterable

from paleomix.common.command import (
    Executable,
    InputFile,
    OptionsType,
    OutputFile,
    ParallelCmds,
    TempOutputFile,
)
from paleomix.common.fileutils import describe_files
from paleomix.node import CommandNode, Node
from paleomix.nodes.samtools import SAMTOOLS_VERSION, merge_bam_files_command
from paleomix.tools import factory


class CoverageNode(CommandNode):
    def __init__(
        self,
        *,
        target_name: str,
        input_file: str,
        output_file: str,
        dependencies: Iterable[Node] = (),
    ) -> None:
        command = factory.new(
            [
                "coverage",
                InputFile(input_file),
                OutputFile(output_file),
                "--target-name",
                target_name,
            ]
        )

        CommandNode.__init__(
            self,
            command=command,
            description=f"calculating coverage for {input_file}",
            dependencies=dependencies,
        )


class DepthHistogramNode(CommandNode):
    def __init__(
        self,
        *,
        target_name: str,
        input_file: str,
        output_file: str,
        dependencies: Iterable[Node] = (),
    ) -> None:
        command = factory.new(
            [
                "depths",
                InputFile(input_file),
                OutputFile(output_file),
                "--target-name",
                target_name,
            ],
        )

        CommandNode.__init__(
            self,
            command=command,
            description=f"calculating depth histogram for {input_file}",
            dependencies=dependencies,
        )


class FilterCollapsedBAMNode(CommandNode):
    def __init__(
        self,
        *,
        input_bams: Iterable[str],
        output_bam: str,
        keep_dupes: bool = True,
        dependencies: Iterable[Node] = (),
    ) -> None:
        input_bams = tuple(input_bams)
        if len(input_bams) > 1:
            merge = merge_bam_files_command(input_bams)
            markdup = factory.new(
                "rmdup_collapsed",
                stdin=merge,
                stdout=output_bam,
            )
            command = ParallelCmds([merge, markdup])
        elif len(input_bams) == 1:
            markdup = command = factory.new(
                ["rmdup_collapsed", InputFile(input_bams[0])],
                stdout=output_bam,
            )
        else:
            raise ValueError("empty list of BAM files")

        if not keep_dupes:
            markdup.append("--remove-duplicates")

        CommandNode.__init__(
            self,
            command=command,
            description="filtering merged-read PCR duplicates in {}".format(
                describe_files(input_bams)
            ),
            dependencies=dependencies,
        )


class FinalizeBAMNode(CommandNode):
    def __init__(
        self,
        in_bams: Iterable[str],
        out_passed: str,
        out_failed: str,
        out_json: str,
        threads: int = 1,
        options: OptionsType | None = None,
        dependencies: Iterable[Node] = (),
    ) -> None:
        in_bams = tuple(in_bams)
        if len(in_bams) > 1:
            merge = merge_bam_files_command(in_bams)
            finalize = factory.new(
                "ngs:finalize_bam",
                stdin=merge,
            )

            command = ParallelCmds([merge, finalize])
        elif len(in_bams) == 1:
            finalize = command = factory.new(
                ["ngs:finalize_bam", InputFile(in_bams[0])]
            )
        else:
            raise ValueError(in_bams)

        finalize.merge_options(
            user_options=options,
            fixed_options={
                "--out-passed": OutputFile(out_passed),
                "--out-failed": OutputFile(out_failed),
                "--out-json": OutputFile(out_json),
                "--threads": threads,
            },
        )

        CommandNode.__init__(
            self,
            description="creating finalized BAMs {!r} and {!r}".format(
                os.path.basename(out_passed),
                os.path.basename(out_failed),
            ),
            command=command,
            dependencies=dependencies,
            threads=threads,
        )


class MaskFASTANode(CommandNode):
    def __init__(
        self,
        in_fasta: str,
        out_fasta: str,
        dependencies: Iterable[Node] = (),
    ) -> None:
        CommandNode.__init__(
            self,
            description=f"creating masked FASTQ file {out_fasta!r}",
            command=factory.new(
                ["ngs:mask_fasta", InputFile(in_fasta)],
                stdout=OutputFile(out_fasta),
            ),
            dependencies=dependencies,
        )


class IntervalsToBedNode(CommandNode):
    def __init__(
        self,
        in_intervals: str,
        out_bed: str,
        dependencies: Iterable[Node] = (),
    ) -> None:
        CommandNode.__init__(
            self,
            description=f"converting intervals to BED for {in_intervals!r}",
            command=factory.new(
                ["ngs:intervals_to_bed", InputFile(in_intervals)],
                stdout=OutputFile(out_bed),
            ),
            dependencies=dependencies,
        )


class CleanupBAMNode(CommandNode):
    def __init__(
        self,
        *,
        in_bam: str,
        in_reference: str,
        out_bam: str,
        max_threads: int = 1,
        paired_end: bool = False,
        alt_optimize: bool = False,
        calculate_md_tags: bool = True,
        options: OptionsType | None = None,
        dependencies: Iterable[Node] = (),
    ) -> None:
        command = factory.new(
            "cleanup",
            stdin=in_bam,
            stdout=out_bam,
            requirements=[
                SAMTOOLS_VERSION,
            ],
        )

        fixed_options: OptionsType = {
            "--fasta": InputFile(in_reference),
            "--temp-prefix": TempOutputFile("bam_cleanup"),
        }

        min_threads = 1
        if paired_end:
            fixed_options["--paired-end"] = None
            min_threads += 1

        if alt_optimize:
            fixed_options["--alt-optimize"] = None
            command.add_extra_files(
                [
                    InputFile(f"{in_reference}.alt"),
                    Executable("bwa-postalt.js"),
                ]
            )
            min_threads += 1

        if calculate_md_tags:
            fixed_options["--calculate-md-tags"] = None
            min_threads += 1

        max_threads = max(min_threads, min(6, max_threads))
        fixed_options["--max-threads"] = max_threads

        command.merge_options(
            user_options=options,
            fixed_options=fixed_options,
        )

        CommandNode.__init__(
            self,
            description=f"cleaning up {in_bam!r}",
            command=command,
            threads=max_threads,
            dependencies=dependencies,
        )
