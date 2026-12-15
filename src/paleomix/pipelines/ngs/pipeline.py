# SPDX-License-Identifier: MIT
# SPDX-FileCopyrightText: 2023 Mikkel Schubert <mikkelsch@gmail.com>
# ruff: noqa: E501
#
from __future__ import annotations

import argparse
import hashlib
import logging
from collections.abc import Generator, Iterable
from typing import Literal

from paleomix.common.command import InputFile, OptionsType
from paleomix.common.layout import Layout
from paleomix.common.utilities import fragment
from paleomix.node import Node
from paleomix.nodes.bcftools import BCFMergeNode
from paleomix.nodes.bwa import BWAAlgorithmNode, BWAIndexNode, BWAMem2IndexNode
from paleomix.nodes.commands import (
    CleanupBAMNode,
    FilterCollapsedBAMNode,
    FinalizeBAMNode,
    IntervalsToBedNode,
    MaskFASTANode,
)
from paleomix.nodes.fastp import FastpNode
from paleomix.nodes.fastqc import FastQCNode
from paleomix.nodes.gatk import (
    ApplyBQSRNode,
    ApplyVQSRNode,
    BaseRecalibratorNode,
    CombineGVCFsNode,
    CreateSequenceDictionaryNode,
    FastqToSamNode,
    GatherVcfsNode,
    GenotypeGVCFs,
    HaplotypeCallerNode,
    ReblockGVCFNode,
    SplitIntervalsNode,
    TranchesPlotsNode,
    VariantRecalibratorNode,
)
from paleomix.nodes.multiqc import MultiQCNode
from paleomix.nodes.samtools import (
    BAMIndexNode,
    BAMStatsNode,
    BAMToCRAMNode,
    FastaIndexNode,
    MarkDupNode,
    TabixIndexNode,
)
from paleomix.nodes.validation import ValidateFASTAFilesNode
from paleomix.pipelines.ngs.config import PipelineTarget

########################################################################################
# Project layout

# File structure with leaf values representing labels used to refer a given path
_LAYOUT = {
    "alignments": {
        "{sample}.{genome}.{storage_format}": "aln_final_passed",
        "{sample}.{genome}.junk.{storage_format}": "aln_final_failed",
    },
    "cache": {
        "samples": {
            "{sample}": {
                "alignments": {
                    "{sample}.{genome}.{library}.runs.{run}.{kind}.bam": "bam_run",
                    "{sample}.{genome}.{library}.cleaned.{run}.{kind}.bam": "bam_clean",
                    "{sample}.{genome}.{library}.rmdup.merged.bam": "bam_rmdup_merged",
                    "{sample}.{genome}.{library}.rmdup.paired.bam": "bam_rmdup_paired",
                    "{sample}.{genome}.{library}.rmdup.paired.metrics.txt": "bam_rmdup_paired_metrics",
                    "{sample}.{genome}.good.bam": "bam_split_passed",
                    "{sample}.{genome}.good.bsqr.bam": "bam_split_passed_bsqr",
                    "{sample}.{genome}.junk.bam": "bam_split_failed",
                },
                "reads": {
                    "{sample}.{library}.{run}.paired_1.fastq.gz": "fastp_paired_1",
                    "{sample}.{library}.{run}.paired_2.fastq.gz": "fastp_paired_2",
                    "{sample}.{library}.{run}.fastq.gz": "fastp_merged",
                    "{sample}.{library}.{run}.unpaired.fastq.gz": "fastp_unpaired",
                    "{sample}.{library}.{run}.unpaired.bam": "fastp_unpaired_bam",
                    "{sample}.{library}.{run}.failed.fastq.gz": "fastp_failed",
                    "{sample}.{library}.{run}.failed.bam": "fastp_failed_bam",
                },
                "haplotypes": {
                    "{sample}.{genome}.{part}.g.vcf.gz": "gvcf_sample_part",
                },
            }
        },
        "haplotypes": {
            "{genome}.{part}.{digest}{ext}": "gvcf_merged_part_batch",
            "{genome}.{part}.g.vcf.gz": "gvcf_merged_part",
            "{genome}.{part}.vcf.gz": "vcf_merged_part",
            "{genome}.{part}.snp.vcf.gz": "vcf_recalibrated_SNP_part",
            "{genome}.{part}.indel.vcf.gz": "vcf_recalibrated_INDEL_part",
        },
        "intervals": {
            "{genome}.{scatter_count:04}": "genome_intervals",
        },
        "genome": {
            "{genome}.masked.fasta": "genome_masked",
        },
    },
    "haplotypes": {
        "{sample}.{genome}.g.vcf.gz": "gvcf_final",
        "{sample}.{genome}.reblocked.g.vcf.gz": "gvcf_final_reblocked",
    },
    "genotypes": {
        "{genome}.vcf.gz": "vcf_final",
    },
    "statistics": {
        "alignments_passed_multiQC": "bam_passed_multiqc_prefix",
        "alignments_failed_multiQC": "bam_failed_multiqc_prefix",
        "alignments": {
            "{sample}.{genome}.recalibration.txt": "bam_recal_training_table",
            "{sample}.{genome}.mapping.json": "bam_split_statistics",
            "{sample}.{genome}.{method}.txt": "bam_stats",
            "fastqc.passed": "bam_fastqc_passed",
            "fastqc.failed": "bam_fastqc_failed",
        },
        "genotyping": {
            "{genome}.recalibration.snp.r": "vcf_recal_training_SNP_r",
            "{genome}.recalibration.snp.tranches": "vcf_recal_training_SNP_trances",
            "{genome}.recalibration.indel.r": "vcf_recal_training_INDEL_r",
            "{genome}.recalibration.indel.tranches": "vcf_recal_training_INDEL_trances",
            "{genome}.recalibration.indel.vcf.gz": "vcf_recal_training_INDEL_vcf",
            "{genome}.recalibration.snp.vcf.gz": "vcf_recal_training_SNP_vcf",
        },
        "reads_pre_trimmed_multiQC": "stats_fastqc_multiqc_pre",
        "reads_trimming_multiQC": "stats_fastp_multiqc",
        "reads_post_trimmed_multiQC": "stats_fastqc_multiqc_post",
        "reads": {
            "fastp": {
                "{sample}": {
                    "{library}": {
                        "{run}.html": "fastp_report_html",
                        "{run}_fastp.json": "fastp_report_json",
                    },
                },
            },
            "pre_trimmed": {
                "{sample}": {
                    "{library}": {
                        "{run}": "stats_fastqc_pre",
                    },
                },
            },
            "post_trimmed": {
                "{sample}": {
                    "{library}": {
                        "{run}": "stats_fastqc_post",
                    },
                },
            },
        },
    },
}


########################################################################################


class Genome:
    def __init__(
        self,
        *,
        args: argparse.Namespace,
        layout: Layout,
        name: str,
        filename: str,
        scatter_counts: dict[str, int],
        subdivision_mode: str,
        bcftools_enabled: bool,
    ) -> None:
        self.validation_node = ValidateFASTAFilesNode(
            input_file=filename,
            output_file=filename + ".validated",
        )

        # Indexing of FASTA file using 'samtools faidx'
        self.faidx_node = FastaIndexNode(
            infile=filename,
            dependencies=[self.validation_node],
        )

        # Indexing of FASTA file using 'bwa index'
        if args.bwa_algorithm == "mem":
            indexing_class = BWAIndexNode
        elif args.bwa_algorithm == "mem2":
            indexing_class = BWAMem2IndexNode
        else:
            raise RuntimeError(f"unexpected BWA algorithm: {args.bwa_algorithm!r}")

        self.bwa_node = indexing_class(
            input_file=filename,
            dependencies=[self.validation_node],
        )

        # Create sequence dictionary (SAM header)
        self.dict_node = CreateSequenceDictionaryNode(
            in_fasta=filename,
            java_options=args.jre_options,
            dependencies=[self.validation_node],
        )

        intervals: dict[int, SplitIntervalsNode] = {}
        for count in set(scatter_counts.values()):
            intervals[count] = SplitIntervalsNode(
                in_reference=filename,
                out_folder=layout.get(
                    "genome_intervals",
                    genome=name,
                    scatter_count=count,
                ),
                options={
                    "--subdivision-mode": subdivision_mode,
                },
                scatter_count=count,
                dependencies=(self.faidx_node, self.dict_node),
            )

        self.name = name
        self.filename = filename
        self.filename_masked: str | None = None

        self.haplotyping_intervals = intervals[scatter_counts["Haplotyping"]].intervals
        self.genotyping_intervals = intervals[scatter_counts["Genotyping"]].intervals

        bcftools: list[Node] = []
        if bcftools_enabled:
            self.filename_masked = layout.get("genome_masked", genome=name)

            # Mask non-ACGT bases in the reference to prevent errors when using BCFtools
            bcftools.append(
                MaskFASTANode(
                    in_fasta=self.filename,
                    out_fasta=self.filename_masked,
                    dependencies=[self.validation_node],
                )
            )

            bcftools.append(FastaIndexNode(self.filename_masked))

            # BCFtools does not support GATK style interval files
            for node in intervals.values():
                for it in node.intervals:
                    it["filename:bed"] = it["filename"] + ".bed"
                    bcftools.append(
                        IntervalsToBedNode(
                            in_intervals=it["filename"],
                            out_bed=it["filename:bed"],
                            dependencies=(node,),
                        )
                    )

        self.dependencies = (
            self.faidx_node,
            self.bwa_node,
            self.dict_node,
            *intervals.values(),
            *bcftools,
        )

    def __str__(self):
        return self.name


def validate_and_index_resources(settings):
    # GATK resource files (VCFs); should be tabix indexed
    gatk_resources = set()
    for mode, options in settings["Genotyping"]["VariantRecalibrator"].items():
        if mode in ("SNP", "INDEL"):
            for key, value in options.items():
                if key.startswith("--resource"):
                    gatk_resources.add(value)

    for filename in gatk_resources:
        yield TabixIndexNode(infile=filename, preset="vcf")


def fastqc_sample_runs(args, _genome, samples, _external_samples, settings):
    settings = settings["Preprocessing"]
    nodes = []

    # 1. FastQC reports for each input file
    for sample, libraries in samples.items():
        for library, lanes in libraries.items():
            for run, files in lanes.items():
                layout = args.layout.update(
                    sample=sample,
                    library=library,
                    run=run,
                )

                nodes.extend(
                    FastQCNode(
                        in_file=filename,
                        out_folder=layout["stats_fastqc_pre"],
                        options=settings["FastQC"],
                    )
                    for filename in files.values()
                )

    # 2. MultiQC report for all files across all samples
    nodes.append(
        MultiQCNode(
            source="fastqc",
            output_prefix=args.layout["stats_fastqc_multiqc_pre"],
            dependencies=nodes,
            options=settings["MultiQC"],
        )
    )

    yield from nodes


def process_fastq_files(args, _genome, samples, _external_samples, settings):
    metadata = settings["Metadata"]
    settings = settings["Preprocessing"]

    settings["Fastp"]["--thread"] = args.max_threads_fastp

    nodes = []
    sample = None
    for sample, libraries in samples.items():
        for library, runs in libraries.items():
            for run, files in runs.items():
                layout = args.layout.update(sample=sample, library=library, run=run)

                # Read trimming, quality filtering, and read merging
                fastp_node = FastpNode(
                    in_fq_1=files[1],
                    in_fq_2=files[2],
                    out_fq_1=layout["fastp_paired_1"],
                    out_fq_2=layout["fastp_paired_2"],
                    out_merged=layout["fastp_merged"],
                    out_unpaired=layout["fastp_unpaired"],
                    out_failed=layout["fastp_failed"],
                    out_html=layout["fastp_report_html"],
                    out_json=layout["fastp_report_json"],
                    options=settings["Fastp"],
                )

                if args.target != PipelineTarget.PREPROCESSING:
                    fastp_node.mark_intermediate_files("*.fastq.gz")

                # Filtered reads and orphan paired end reads are converted to unmapped
                # BAM alignments so that they can be merged into the final junk BAM
                for key in ("failed", "unpaired"):
                    to_sam_task = FastqToSamNode(
                        in_fastq=layout[f"fastp_{key}"],
                        out_bam=layout[f"fastp_{key}_bam"],
                        options={
                            # Marked as coordinate sorted for faster conversion/merging
                            "--SORT_ORDER": "coordinate",
                            "--READ_GROUP_NAME": run,
                            "--PLATFORM": metadata["Platform"],
                            "--SAMPLE_NAME": sample,
                            "--LIBRARY_NAME": library,
                            "--PLATFORM_UNIT": run,
                            "--DESCRIPTION": f"{key.title()} reads",
                        },
                        dependencies=[fastp_node],
                    )

                    if args.target != PipelineTarget.PREPROCESSING:
                        to_sam_task.mark_intermediate_files()

                    yield to_sam_task

                nodes.append(fastp_node)

                yield fastp_node

    # MultiQC report of reports generated by fastp
    layout = args.layout.update(sample=sample)

    yield MultiQCNode(
        source="fastp",
        output_prefix=layout["stats_fastp_multiqc"],
        options=settings["MultiQC"],
        dependencies=nodes,
    )


def fastqc_trimmed_reads(args, _genome, samples, _external_samples, settings):
    settings = settings["Preprocessing"]
    nodes = []

    # 1. FastQC reports for each input file
    for sample, libraries in samples.items():
        for library, lanes in libraries.items():
            for run in lanes:
                layout = args.layout.update(
                    sample=sample,
                    library=library,
                    run=run,
                )

                for read_type in ("fastp_merged", "fastp_paired_1", "fastp_paired_2"):
                    nodes.append(
                        FastQCNode(
                            in_file=layout[read_type],
                            out_folder=layout["stats_fastqc_post"],
                            options=settings["FastQC"],
                        )
                    )

    # 2. MultiQC report for all files across all samples
    nodes.append(
        MultiQCNode(
            source="fastqc",
            output_prefix=args.layout["stats_fastqc_multiqc_post"],
            dependencies=nodes,
            options=settings["MultiQC"],
        )
    )

    return nodes


def map_sample_runs(args, genome, samples, _external_samples, settings):
    metadata = settings["Metadata"]
    bwa_settings = dict(settings["ReadMapping"]["BWAMem"])
    bwa_threads = args.max_threads_bwa
    cram_on = settings["ReadMapping"]["StorageFormat"] == "cram"

    for sample, libraries in samples.items():
        for library, runs in libraries.items():
            mapped_reads = {
                "merged": [],
                "paired": [],
                "unmapped": [],
            }

            for run in runs:
                layout = args.layout.update(sample=sample, library=library, run=run)

                for read_type in ("fastp_failed_bam", "fastp_unpaired_bam"):
                    mapped_reads["unmapped"].append(layout[read_type])

                filenames = {
                    "paired": (layout["fastp_paired_1"], layout["fastp_paired_2"]),
                    "merged": (layout["fastp_merged"], None),
                }

                for name, (filename_1, filename_2) in filenames.items():
                    layout = layout.update(kind=name)
                    mapped_reads[name].append(layout["bam_clean"])

                    yield BWAAlgorithmNode(
                        reference=genome.filename,
                        input_file_1=filename_1,
                        input_file_2=filename_2,
                        output_file=layout["bam_run"],
                        # FIXME: Remove constructor option and only use -t instead?
                        algorithm=args.bwa_algorithm,
                        alt_aware=True,
                        threads=bwa_threads,
                        options=bwa_settings,
                    ).mark_intermediate_files()

                    yield CleanupBAMNode(
                        in_bam=layout["bam_run"],
                        in_reference=genome.filename,
                        out_bam=layout["bam_clean"],
                        paired_end=filename_2 is not None,
                        alt_optimize=True,
                        max_threads=bwa_threads,
                        calculate_md_tags=not cram_on,
                        options={
                            "--rg-id": run,
                            "--rg": [
                                "PL:" + metadata["Platform"],
                                "SM:" + sample,
                                "LB:" + library,
                                "PU:" + run,
                                "DS:" + name.title() + " reads",
                            ],
                        },
                    ).mark_intermediate_files()

            libraries[library] = mapped_reads


def filter_pcr_duplicates(args, _genome, samples, _external_samples, settings):
    mode = settings["ReadMapping"]["PCRDuplicates"]["mode"]
    if mode == "skip":
        for libraries in samples.values():
            for library, read_types in libraries.items():
                bam_files = []
                for library_files in read_types.values():
                    bam_files.extend(library_files)

                libraries[library] = bam_files

        return
    elif mode not in ("mark", "filter"):
        raise RuntimeError(f"unknown PCRDuplicates mode {mode!r}")

    markdup_options: OptionsType = {}
    if mode == "filter":
        markdup_options["-r"] = None
    if args.max_threads_samtools > 1:
        markdup_options["--threads"] = args.max_threads_samtools

    for sample, libraries in samples.items():
        for library, read_types in libraries.items():
            layout = args.layout.update(sample=sample, library=library)

            yield MarkDupNode(
                in_bams=read_types["paired"],
                out_bam=layout["bam_rmdup_paired"],
                out_stats=layout["bam_rmdup_paired_metrics"],
                options=markdup_options,
            ).mark_intermediate_files()

            yield FilterCollapsedBAMNode(
                input_bams=read_types["merged"],
                output_bam=layout["bam_rmdup_merged"],
                keep_dupes=mode == "mark",
            ).mark_intermediate_files()

            libraries[library] = [
                layout["bam_rmdup_paired"],
                layout["bam_rmdup_merged"],
            ]

            libraries[library].extend(read_types["unmapped"])


def merge_samples_alignments(args, _genome, samples, _external_samples, settings):
    bsqr_on = settings["ReadMapping"]["ApplyBQSR"]["Enabled"]
    cram_on = settings["ReadMapping"]["StorageFormat"] == "cram"

    out_passed_key = "bam_split_passed" if (cram_on or bsqr_on) else "aln_final_passed"
    out_failed_key = "bam_split_failed" if cram_on else "aln_final_failed"
    settings[":alignments:"] = {"pass": out_passed_key, "fail": out_failed_key}

    for sample, libraries in samples.items():
        input_libraries = []
        for library in libraries.values():
            input_libraries.extend(library)

        # BAM may require additional processing following filtering
        layout = args.layout.update(sample=sample)

        # Split BAM into file containing proper alignment and BAM containing junk
        split = FinalizeBAMNode(
            in_bams=input_libraries,
            out_passed=layout[out_passed_key],
            out_failed=layout[out_failed_key],
            out_json=layout["bam_split_statistics"],
            threads=args.max_threads_samtools,
        )

        index = samples[sample] = BAMIndexNode(
            infile=layout[out_passed_key],
            dependencies=[split],
            options={
                "-@": args.max_threads_samtools,
            },
        )

        if bsqr_on:
            split.mark_intermediate_files(layout[out_passed_key])
            index.mark_intermediate_files()
        elif cram_on:
            split.mark_intermediate_files("*.bam")
            index.mark_intermediate_files()

        yield index


def recalibrate_nucleotides(args, genome, samples, _external_samples, settings):
    if settings["ReadMapping"]["ApplyBQSR"]["Enabled"]:
        train_bsqr_options = dict(settings["ReadMapping"]["BaseRecalibrator"])
        # FIXME: Nicer way to specify known sites. Maybe just remove known_sites param?
        train_bsqr_known_sites = train_bsqr_options.pop("--known-sites")

        apply_bsqr_options = dict(settings["ReadMapping"]["ApplyBQSR"])
        apply_bsqr_options.pop("Enabled")

        storage_format = settings["ReadMapping"]["StorageFormat"]
        in_passed_key = settings[":alignments:"]["pass"]
        out_passed_key = settings[":alignments:"]["pass"] = (
            "bam_split_passed_bsqr" if storage_format == "cram" else "aln_final_passed"
        )

        for sample in samples:
            layout = args.layout.update(sample=sample)

            model = BaseRecalibratorNode(
                in_reference=genome.filename,
                in_known_sites=train_bsqr_known_sites,
                in_bam=layout[in_passed_key],
                out_table=layout["bam_recal_training_table"],
                options=train_bsqr_options,
                java_options=args.jre_options,
            )

            apply = ApplyBQSRNode(
                in_node=model,
                out_bam=layout[out_passed_key],
                options=apply_bsqr_options,
                java_options=args.jre_options,
                dependencies=[model],
            )

            if storage_format == "cram":
                apply.mark_intermediate_files("*.bam")

            yield apply


def final_bam_stats(args, genome, samples, _external_samples, settings):
    in_passed_key = settings[":alignments:"]["pass"]
    in_failed_key = settings[":alignments:"]["fail"]

    fastqc_passed_nodes: list[Node] = []
    fastqc_failed_nodes: list[Node] = []
    for sample in samples:
        for method in ("stats", "idxstats", "flagstats"):
            layout = args.layout.update(sample=sample, method=method)

            yield BAMStatsNode(
                method=method,
                infile=layout[in_passed_key],
                outfile=layout["bam_stats"],
                reference=genome.filename,
                options={
                    # Reasonable performance gains from using up to 3-4 threads
                    "--threads": 3,
                },
            )

        layout = args.layout.update(sample=sample)

        # FastQC of proper alignments
        fastqc_passed_nodes.append(
            FastQCNode(
                in_file=layout[in_passed_key],
                out_folder=layout["bam_fastqc_passed"],
            )
        )

        # FastQC of unmapped/filtered reads
        fastqc_failed_nodes.append(
            FastQCNode(
                in_file=layout[in_failed_key],
                out_folder=layout["bam_fastqc_failed"],
            )
        )

    yield MultiQCNode(
        source="fastqc",
        output_prefix=args.layout["bam_passed_multiqc_prefix"],
        dependencies=fastqc_passed_nodes,
    )

    yield MultiQCNode(
        source="fastqc",
        output_prefix=args.layout["bam_failed_multiqc_prefix"],
        dependencies=fastqc_failed_nodes,
    )


def convert_to_cram(args, genome, samples, _external_samples, settings):
    if settings["ReadMapping"]["StorageFormat"] == "cram":
        in_passed_key = settings[":alignments:"]["pass"]
        in_failed_key = settings[":alignments:"]["fail"]

        for sample in samples:
            layout = args.layout.update(sample=sample)

            for in_key, out_key in (
                (in_passed_key, "aln_final_passed"),
                (in_failed_key, "aln_final_failed"),
            ):
                yield BAMToCRAMNode(
                    in_bam=layout[in_key],
                    out_cram=layout[out_key],
                    reference=genome.filename,
                    threads=args.max_threads_samtools,
                )


def haplotype_samples(args, genome, samples, external_samples, settings):
    settings = settings["Genotyping"]
    layout = args.layout.update(genome=genome.name)

    # Collect list of sample names and source (BAM) files
    sample_files = [
        (sample, layout.get("aln_final_passed", sample=sample)) for sample in samples
    ]

    # Genotype external samples if required
    for sample, files in external_samples.items():
        if files["BAM"] is not None and files["gVCF"] is None:
            yield BAMIndexNode(infile=files["BAM"])

            sample_files.append((sample, files["BAM"]))

    for sample, source_bam in sorted(sample_files):
        layout = layout.update(sample=sample)

        gvcfs: list[str] = []
        for interval in genome.haplotyping_intervals:
            out_gvcf = layout.get("gvcf_sample_part", part=interval["name"])
            gvcfs.append(out_gvcf)

            yield HaplotypeCallerNode(
                in_reference=genome.filename,
                in_bam=source_bam,
                out_vcf=out_gvcf,
                options={
                    "--intervals": InputFile(interval["filename"]),
                    **settings["HaplotypeCaller"],
                },
                java_options=args.jre_options,
            ).mark_intermediate_files()

        # The final gVCFs are used to ease addition of new samples to old runs
        yield GatherVcfsNode(
            # Note that in_vcfs must be in genomic order
            in_vcfs=gvcfs,
            out_vcf=layout["gvcf_final"],
            java_options=args.jre_options,
        )

        yield TabixIndexNode(infile=layout["gvcf_final"], preset="vcf")

        if settings["ReblockGVCFs"]["Enabled"]:
            yield ReblockGVCFNode(
                in_reference=genome.filename,
                in_vcf=layout.get("gvcf_final"),
                out_vcf=layout.get("gvcf_final_reblocked"),
                options=settings["ReblockGVCFs"],
                java_options=args.jre_options,
            )


def _batch_vcf_merges(
    layout: Layout,
    batch_key: str,
    final_key: str,
    filenames: list[str],
    max_files: int = 100,
) -> Iterable[tuple[bool, str, list[str]]]:
    filenames = sorted(filenames)

    while len(filenames) > max_files:
        new_filenames: list[str] = []
        for batch in fragment(max_files, filenames):
            hasher = hashlib.new("md5")  # noqa: S324
            for filename in batch:
                hasher.update(filename.encode())
                hasher.update(b"\0")
            digest = hasher.hexdigest()

            filename = layout.get(batch_key, digest=digest)
            new_filenames.append(filename)
            yield False, filename, list(batch)

        filenames = new_filenames

    yield True, layout[final_key], filenames


def genotype_samples(args, genome, samples, external_samples, settings):
    layout = args.layout.update(genome=genome)
    settings = settings["Genotyping"]

    gvcf_key = (
        "gvcf_final_reblocked" if settings["ReblockGVCFs"]["Enabled"] else "gvcf_final"
    )

    # Collect list of sample names and source (gVCF) files
    sample_files = [(sample, layout.get(gvcf_key, sample=sample)) for sample in samples]

    # Genotype external samples if required
    for sample, files in external_samples.items():
        if files["gVCF"] is not None:
            sample_files.append((sample, files["gVCF"]))
        elif files["BAM"] is not None:
            # gVCF will have been generated in `haplotype_samples`
            sample_files.append((sample, layout.get(gvcf_key, sample=sample)))

    vcfs: list[str] = []
    gvcfs = [filename for _sample, filename in sorted(sample_files)]
    for interval in genome.genotyping_intervals:
        # Combine per-sample gVCFs into into multi-sample partial gVCF
        method = settings["CombineGVCFs"]["Method"]
        layout = args.layout.update(
            part=interval["name"],
            ext=".g.vcf.gz" if method == "GATK" else ".bcf",
        )

        batches = _batch_vcf_merges(
            layout=layout,
            batch_key="gvcf_merged_part_batch",
            final_key="gvcf_merged_part",
            filenames=gvcfs,
        )

        for is_final, out_file, in_files in batches:
            if method == "GATK":
                node = CombineGVCFsNode(
                    in_reference=genome.filename,
                    in_variants=in_files,
                    out_vcf=out_file,
                    java_options=args.jre_options,
                    options={
                        **settings["CombineGVCFs"]["GATK"],
                        "--intervals": InputFile(interval["filename"]),
                        "--ignore-variants-starting-outside-interval": "true",
                    },
                )
            elif method == "bcftools":
                output_type = "z4" if is_final else "b"
                index_fmt = "tbi" if is_final else "csi"

                node = BCFMergeNode(
                    in_variants=in_files,
                    out_variants=out_file,
                    options={
                        **settings["CombineGVCFs"]["BCFTools"],
                        "--output-type": output_type,
                        # BCFtools requires a masked FASTA since it will use non-ACGTN as is
                        "--gvcf": InputFile(genome.filename_masked),
                        "--regions-overlap": "pos",
                        "--regions-file": InputFile(interval["filename:bed"]),
                        f"--write-index={index_fmt}": None,
                    },
                )
            else:
                raise NotImplementedError(settings["CombineGVCFs"])

            node.mark_intermediate_files()
            yield node

        # Genotype partial multi-sample gVCF
        yield GenotypeGVCFs(
            in_reference=genome.filename,
            in_gvcf=layout["gvcf_merged_part"],
            out_vcf=layout["vcf_merged_part"],
            options=settings["GenotypeGVCFs"],
            java_options=args.jre_options,
        ).mark_intermediate_files()

        vcfs.append(layout["vcf_merged_part"])


def recalibrate_genotypes(args, genome, _samples, _external_samples, settings):
    settings = settings["Genotyping"]
    if not settings["VariantRecalibrator"]["Enabled"]:
        return

    layout = args.layout.update(genome=genome)

    yield from _recalibrate_vcf_files(
        args=args,
        genome=genome,
        settings=settings,
        layout=layout,
        mode="SNP",
        in_vcf_key="vcf_merged_part",
        out_vcf_key="vcf_recalibrated_SNP_part",
    )

    # INDEL training and recalibration (training is done in parallel, see below)
    yield from _recalibrate_vcf_files(
        args=args,
        genome=genome,
        settings=settings,
        layout=layout,
        mode="INDEL",
        in_vcf_key="vcf_recalibrated_SNP_part",
        out_vcf_key="vcf_recalibrated_INDEL_part",
    )

    if settings["ApplyVQSR"]["Enabled"]:
        vcfs: list[str] = [
            layout.get("vcf_recalibrated_INDEL_part", part=interval["name"])
            for interval in genome.genotyping_intervals
        ]

        yield GatherVcfsNode(
            # Note that in_vcfs must be in genomic order
            in_vcfs=vcfs,
            out_vcf=layout["vcf_final"],
            java_options=args.jre_options,
        )

        yield TabixIndexNode(infile=layout["vcf_final"], preset="vcf")


def _recalibrate_vcf_files(
    args,
    genome: Genome,
    settings,
    layout: Layout,
    in_vcf_key: str,
    out_vcf_key: str,
    mode: Literal["SNP", "INDEL"],
) -> Generator[Node]:
    # Training is always done on the "raw" VCF to allow SNP/INDEL training in parallel
    in_variants: list[str] = [
        layout.get("vcf_merged_part", part=interval["name"])
        for interval in genome.genotyping_intervals
    ]

    # 1. Build models for SNP/INDEL recalibration
    model_node = VariantRecalibratorNode(
        mode=mode,
        in_reference=genome.filename,
        in_variants=in_variants,
        out_recal=layout[f"vcf_recal_training_{mode}_vcf"],
        out_tranches=layout[f"vcf_recal_training_{mode}_trances"],
        out_r_plot=layout[f"vcf_recal_training_{mode}_r"],
        options=settings["VariantRecalibrator"][mode],
        java_options=args.jre_options,
    )

    # 2. Custom tranche plot/table for SNPs/indels
    yield TranchesPlotsNode(
        input_table=layout[f"vcf_recal_training_{mode}_trances"],
        output_prefix=layout[f"vcf_recal_training_{mode}_trances"],
        dependencies=[model_node],
    )

    if settings["ApplyVQSR"]["Enabled"]:
        for interval in genome.genotyping_intervals:
            layout = layout.update(part=interval["name"])

            # 3. Apply SNP/INDEL recalibration to partial BAMs
            # The VCFs are gathered (see above) and can safely be deleted afterwards
            yield ApplyVQSRNode(
                mode=mode,
                in_vcf=layout.get(in_vcf_key, part=interval["name"]),
                in_node=model_node,
                out_vcf=layout.get(out_vcf_key, part=interval["name"]),
                options=settings["ApplyVQSR"][mode],
                java_options=args.jre_options,
            ).mark_intermediate_files()


def build_pipeline(args, project):
    pipeline = []

    samples = project["Samples"]
    external_samples = project["ExternalSamples"]
    settings = project["Settings"]

    # FIXME: Maybe allow different tools to have different options
    args.jre_options = [
        *settings["JavaOptions"],
        # Performance profile for longer running tasks
        "-server",
        # Default temporary directory used by individual commands
        "-Djava.io.tmpdir=%(TEMP_DIR)s",
        # Disable graphical components
        "-Djava.awt.headless=true",
        # Single threaded garbage collection to make CPU usage predictable
        "-XX:+UseSerialGC",
    ]

    # It is difficult to predict exactly how much memory a given task will use so
    # instead the limits are loosened and users are encouraged to use tools like
    # `earlyoom` to avoid running out of memory.
    for value in args.jre_options:
        if value.startswith(("-Xmx", "-XX:MaxRAMPercentage=")):
            break
    else:
        args.jre_options.append("-XX:MaxRAMPercentage=95.0")

    args.layout = Layout(
        {"{root}": _LAYOUT},
        root=args.output,
        # Configure genome for all steps; only one genome supported per project
        genome=project["Genome"]["Name"],
        storage_format=settings["ReadMapping"]["StorageFormat"],
    )

    # 1. Validate and process genome
    genome = Genome(
        args=args,
        layout=args.layout,
        name=project["Genome"]["Name"],
        filename=project["Genome"]["Path"],
        scatter_counts=project["Genome"]["ScatterCount"],
        subdivision_mode=project["Genome"]["SubdivisionMode"],
        bcftools_enabled=project["Settings"]["Genotyping"]["CombineGVCFs"]["Method"]
        == "bcftools",
    )

    pipeline.extend(genome.dependencies)

    # 2. Validate and index resource files
    pipeline.extend(validate_and_index_resources(settings))

    if not (samples or external_samples):
        logger = logging.getLogger(__name__)
        logger.warning(
            "Project does not contain any samples; genomes will be prepared for later "
            "use, but no mapping/genotyping will be performed"
        )

        return pipeline

    analytical_steps = {
        PipelineTarget.PREPROCESSING: (
            # 3. Do quality analysis of input FASTQ files
            fastqc_sample_runs,
            # 4. Process FASTQ files to produce mapping-ready reads
            process_fastq_files,
            # 5. Do quality analysis of trimmed FASTQ files
            fastqc_trimmed_reads,
        ),
        PipelineTarget.ALIGNMENTS: (
            # 6. Map merged runs to genome and genotype samples
            map_sample_runs,
            # 7. Filter (mark) PCR duplicates for merged and paired reads
            filter_pcr_duplicates,
            # 8. Merged PCR duplicate filtered libraries to produce an intermediate BAM.
            merge_samples_alignments,
            # 9. Recalibrate base qualities using known variable sites
            recalibrate_nucleotides,
            # 10. Collect statistics for the final, processed BAM files
            final_bam_stats,
            # 11. (Optionally) convert BAMs to CRAM
            convert_to_cram,
        ),
        PipelineTarget.HAPLOTYPES: (
            # 12. Call haplotypes for each sample
            haplotype_samples,
        ),
        PipelineTarget.GENOTYPES: (
            # 13. Call genotypes for the combined set of samples
            genotype_samples,
            # 14. Recalibrate haplotype qualities using known variants
            recalibrate_genotypes,
        ),
    }

    for target, functions in analytical_steps.items():
        for func in functions:
            pipeline.extend(func(args, genome, samples, external_samples, settings))

        if target == args.target:
            break

    return pipeline
