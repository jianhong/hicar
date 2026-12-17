// TODO nf-core: If in doubt look at other nf-core/subworkflows to see how we are doing things! :)
//               https://github.com/nf-core/modules/tree/master/subworkflows
//               You can also ask for help via your pull request or on the #subworkflows channel on the nf-core Slack workspace:
//               https://nf-co.re/join
// TODO nf-core: A subworkflow SHOULD import at least two modules

include { SAMTOOLS_SORT      } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_STATS     } from '../../../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_FLAGSTAT  } from '../../../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_DEPTH     } from '../../../modules/nf-core/samtools/depth/main'
include { SAMTOOLS_IDXSTATS  } from '../../../modules/nf-core/samtools/idxstats/main'

workflow BAM_STAT {

    take:
    bam_ch
    fasta_fai_ch
    bed_ch

    main:
    SAMTOOLS_SORT(bam_ch, fasta_fai_ch, "bai")
    SAMTOOLS_SORT.out.bam.join(SAMTOOLS_SORT.out.index).set{sorted_bam_index}

    SAMTOOLS_STATS(sorted_bam_index, fasta_fai_ch)
    SAMTOOLS_FLAGSTAT(sorted_bam_index)
    SAMTOOLS_DEPTH(sorted_bam_index.combine(bed_ch.first()), fasta_fai_ch)
    SAMTOOLS_IDXSTATS(sorted_bam_index)


   

    emit:
    sorted_bam = SAMTOOLS_SORT.out.bam
    bam_index = SAMTOOLS_SORT.out.index
    sorted_bam_index = sorted_bam_index
    stats = SAMTOOLS_STATS.out.stats
    flagstat = SAMTOOLS_FLAGSTAT.out.flagstat
    depth_tsv = SAMTOOLS_DEPTH.out.tsv
    idxstats = SAMTOOLS_IDXSTATS.out.idxstats
}
