package org.broadinstitute.hellbender.tools.walkers.annotator.flow;

import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFHeaderLineType;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.engine.ReadsDataSource;
import org.broadinstitute.hellbender.engine.ReadsPathDataSource;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceFileSource;
import org.broadinstitute.hellbender.testutils.ArtificialAnnotationUtils;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedAlignmentArgumentCollection;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.io.IOUtils;
import org.broadinstitute.hellbender.utils.read.FlowBasedRead;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines;
import org.testng.Assert;
import org.testng.annotations.Test;
import org.testng.annotations.DataProvider;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Unit tests for HmerIndelBiasAnnotation
 *
 * This test class validates the basic functionality of the HmerIndelBiasAnnotation class,
 * focusing on interface compliance and basic properties that can be tested without
 * complex mocking of flow-based reads and reference contexts.
 */
public class HmerIndelBiasTest extends GATKBaseTest {
    private static final String SAMPLE = "NA12878";
    public static final String TEST_FILES_DIR = toolsTestDir + "walkers/annotator/flow/";

    @Test
    public void testDescription(){
        String[] constants = {GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY, GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY};
        VCFFormatHeaderLine[] hlines    = {GATKVCFHeaderLines.getFormatLine(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY),
                GATKVCFHeaderLines.getFormatLine(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY)};
        for (VCFFormatHeaderLine hline : hlines) {
            Assert.assertEquals(hline.getCountType(), VCFHeaderLineCount.R);
            Assert.assertEquals(hline.getType(), VCFHeaderLineType.Integer);
        }
        Assert.assertEquals(new HmerIndelBias().getKeyNames(), new ArrayList<>(Arrays.asList(constants)));
        Assert.assertEquals(new HmerIndelBias().getDescriptions(), new ArrayList<>(Arrays.asList(hlines)));
    }

    @DataProvider(name = "hmerIndelBiasCases")
    public Object[][] hmerIndelBiasCases() {
        return new Object[][] {
                {
                        Allele.create("C", true), // REF
                        Allele.create("G"),       // ALT
                        TEST_FILES_DIR + "no_variant.bam", // BAM
                        new SimpleInterval("ref", 150, 150), // Location
                        false,
                        null, // Expected X_HIB_DOWN
                        null, // Expected X_HIB_UP
                        "NoVariant"
                },
                {
                        Allele.create("G", true),
                        Allele.create("GT"),
                        TEST_FILES_DIR + "hmer_ins_122.bam",
                        new SimpleInterval("ref", 122, 122),
                        true,
                        new int[]{0, 0},
                        new int[]{24, 0},
                        "HmerInsVariant"
                },
                {
                        Allele.create("GT", true),
                        Allele.create("G"),
                        TEST_FILES_DIR + "hmer_del_122.bam",
                        new SimpleInterval("ref", 122, 123),
                        true,
                        new int[]{20, 0},
                        new int[]{0, 0},
                        "HmerDelVariant"
                },

                {
                        Allele.create("C", true),
                        Allele.create("G"),
                        TEST_FILES_DIR + "snp_150.bam",
                        new SimpleInterval("ref", 150, 150),
                        false,
                        null,
                        null,
                        "SNPVariant"
                },
                {
                        Allele.create("G", true),
                        Allele.create("GA"),
                        TEST_FILES_DIR + "indel_150.bam",
                        new SimpleInterval("ref", 150, 150),
                        false,
                        null,
                        null,
                        "NonHmerVariant"
                }


        };
    }

    @Test(dataProvider = "hmerIndelBiasCases")
    public void testHmerIndelBiasAnnotation(
            Allele REF,
            Allele ALT,
            String bamPath,
            SimpleInterval interval,
            boolean outputExpected,
            int[] expectedDown,
            int[] expectedUp,
            String testName
    ) {
        final List<Allele> ALLELES = Arrays.asList(REF, ALT);

        final CachingIndexedFastaSequenceFile referenceReader =
                new CachingIndexedFastaSequenceFile(IOUtils.getPath(TEST_FILES_DIR + "ref.fa"));

        final ReadsDataSource readsDataSource =
                new ReadsPathDataSource(IOUtils.getPath(bamPath));

        List<GATKRead> refReads = new ArrayList<>();
        List<GATKRead> altReads = new ArrayList<>();
        for (GATKRead read : readsDataSource) {
            refReads.add(new FlowBasedRead(read, "TGCA", 20, new FlowBasedAlignmentArgumentCollection()));
        }

        HmerIndelBias annotator = new HmerIndelBias();

        final int dpDepth = 50;
        final Genotype gAC = new GenotypeBuilder(SAMPLE, ALLELES).DP(dpDepth).make();
        final double log10PError = -5;

        final AlleleLikelihoods<GATKRead, Allele> likelihoods =
                ArtificialAnnotationUtils.makeLikelihoods(SAMPLE, refReads, altReads, -100.0, -100.0, REF, ALT);

        final VariantContext vc = new VariantContextBuilder("test", "ref", interval.getStart(), interval.getEnd(), ALLELES)
                .log10PError(log10PError).genotypes(Arrays.asList(gAC)).make();

        final GenotypeBuilder gb = new GenotypeBuilder(gAC);
        SimpleInterval referenceInterval = new SimpleInterval(vc.getContig(), vc.getStart()-20, vc.getEnd()+20);
        ReferenceContext refContext = new ReferenceContext(new ReferenceFileSource(IOUtils.getPath(TEST_FILES_DIR + "ref.fa")), referenceInterval);

        annotator.annotate(refContext, vc, gAC, gb, likelihoods);
        final Genotype annotated = gb.make();
        if (outputExpected){
            Assert.assertTrue(annotated.hasExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY), "Test: " + testName);
            Assert.assertTrue(annotated.hasExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY), "Test: " + testName);
            final int[] down = (int[]) annotated.getExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY);
            final int[] up = (int[]) annotated.getExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY);
            // Number=R: one value per allele, in VCF allele order
            Assert.assertEquals(down.length, vc.getNAlleles(), "Test: " + testName);
            Assert.assertEquals(up.length, vc.getNAlleles(), "Test: " + testName);
            Assert.assertEquals(down, expectedDown, "Test: " + testName);
            Assert.assertEquals(up, expectedUp, "Test: " + testName);
        } else {
            Assert.assertFalse(annotated.hasExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY), "Test: " + testName);
            Assert.assertFalse(annotated.hasExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY), "Test: " + testName);
        }

        referenceReader.close();
        readsDataSource.close();
    }

    @Test
    public void testUninformativeReadsAreNotCounted() {
        // Same hmer insertion as HmerInsVariant (24 REF reads lean up there), but every read has equal REF/ALT
        // likelihoods. Such reads are tie-broken to REF by bestAllelesBreakingTies and must not be counted (as in AD).
        final Allele REF = Allele.create("G", true);
        final Allele ALT = Allele.create("GT");
        final List<Allele> ALLELES = Arrays.asList(REF, ALT);
        final ReadsDataSource readsDataSource = new ReadsPathDataSource(IOUtils.getPath(TEST_FILES_DIR + "hmer_ins_122.bam"));
        final List<GATKRead> uninformativeReads = new ArrayList<>();
        for (GATKRead read : readsDataSource) {
            uninformativeReads.add(new FlowBasedRead(read, "TGCA", 20, new FlowBasedAlignmentArgumentCollection()));
        }
        final AlleleLikelihoods<GATKRead, Allele> likelihoods = ArtificialAnnotationUtils.makeLikelihoods(
                SAMPLE, Collections.emptyList(), Collections.emptyList(), uninformativeReads, -100.0, -100.0, -1.0, REF, ALT);

        final Genotype g = new GenotypeBuilder(SAMPLE, ALLELES).DP(50).make();
        final VariantContext vc = new VariantContextBuilder("test", "ref", 122, 122, ALLELES)
                .log10PError(-5).genotypes(Arrays.asList(g)).make();
        final GenotypeBuilder gb = new GenotypeBuilder(g);
        final ReferenceContext refContext = new ReferenceContext(new ReferenceFileSource(IOUtils.getPath(TEST_FILES_DIR + "ref.fa")),
                new SimpleInterval(vc.getContig(), vc.getStart() - 20, vc.getEnd() + 20));

        new HmerIndelBias().annotate(refContext, vc, g, gb, likelihoods);
        final Genotype annotated = gb.make();
        Assert.assertEquals((int[]) annotated.getExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_DOWN_KEY), new int[]{0, 0});
        Assert.assertEquals((int[]) annotated.getExtendedAttribute(GATKVCFConstants.FLOW_HMER_INDEL_BIAS_UP_KEY), new int[]{0, 0});
        readsDataSource.close();
    }

}
