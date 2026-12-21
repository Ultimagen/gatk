package org.broadinstitute.hellbender.utils.read;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.tools.FlowBasedArgumentCollection;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.File;
import java.nio.file.FileSystems;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;


public class FlowBasedReadUtilsUnitTest extends GATKBaseTest{
    @Test
    void testReadGroupParsing(){
        final String    testResourceDir = publicTestDir + "org/broadinstitute/hellbender/utils/read/flow/reads/";
        final String inputDir = testResourceDir + "/input/";

        final Path inputFile = FileSystems.getDefault().getPath(inputDir, "sample_mc.bam");
        final SamReader reader = SamReaderFactory.makeDefault().open(new File(inputFile.toString()));
        SAMFileHeader header = reader.getFileHeader();
        SAMReadGroupRecord rg1 = header.getReadGroup("UGAv3-72");
        FlowBasedReadUtils.ReadGroupInfo frg1 = new FlowBasedReadUtils.ReadGroupInfo(rg1);
        assert(frg1.maxClass==12);
        assert(frg1.flowOrder.startsWith("TGCA"));
        assert(frg1.flowOrder.startsWith("TGCA"));
        assert(frg1.isFlowPlatform);

        SAMReadGroupRecord rg2 = header.getReadGroup("UGAv3-73");
        FlowBasedReadUtils.ReadGroupInfo frg2 = new FlowBasedReadUtils.ReadGroupInfo(rg2);
        assert(frg2.maxClass==20);
        assert(frg2.flowOrder.startsWith("TGCA"));
        assert(frg2.isFlowPlatform);
        SAMReadGroupRecord rg3 = header.getReadGroup("UGAv3-74");
        FlowBasedReadUtils.ReadGroupInfo frg3 = new FlowBasedReadUtils.ReadGroupInfo(rg3);
        assert(!frg3.isFlowPlatform);

    }

    //testing that an occasional read with tp (but not ULTIMA) does not get identified as flow-based.
    // Here the read group is:
    // @RG	ID:test	SM:HG001	PL:ILLUMINA
    // but the reads have tp because they were aligned with minimap2:
    // 20FUKAAXX100202:5:43:9081:11499/2	272	chr14_GL000009v2_random	156269	...	tp:A:S	cm:i:12	s1:i:87	de:f:0.0099	rl:i:0
    @Test
    void testNonFlowReadGroupParsing(){
        final String    testResourceDir = publicTestDir + "org/broadinstitute/hellbender/utils/read/flow/reads/";
        final String inputDir = testResourceDir + "/input/";

        final Path inputFile = FileSystems.getDefault().getPath(inputDir, "non_flow_reads_with_tp.bam");
        final SamReader reader = SamReaderFactory.makeDefault().open(new File(inputFile.toString()));
        SAMFileHeader header = reader.getFileHeader();
        SAMRecord read = reader.iterator().next();
        GATKRead gread = new SAMRecordToGATKReadAdapter(read);
        assert(FlowBasedReadUtils.hasFlowTags(gread));
        FlowBasedReadUtils.ReadGroupInfo frg1 = FlowBasedReadUtils.getReadGroupInfo(header, gread);
        assert(!frg1.isFlowPlatform);
    }

    private GATKRead makeRead(final byte[] bases, final boolean isReverse) {

        byte[] quals = new byte[bases.length];

        final String cigar = String.format("%dM", bases.length);
        GATKRead read = ArtificialReadUtils.createArtificialRead(bases, quals, cigar);
        read.setPosition("chr1",100);
        read.setIsReverseStrand(isReverse);
        return read;
    }

    @DataProvider(name="isFlowPlatform")
    Object[][] getIsFlowPlatformInputs() {
        List<Object[]> tests = new ArrayList<>();
        SAMFileHeader hdr = new SAMFileHeader();

        GATKRead read1 = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        SAMReadGroupRecord rg1 = new SAMReadGroupRecord("rg1");
        rg1.setPlatform("ILLUMINA");
        read1.setReadGroup("rg1");
        hdr.addReadGroup(rg1);
        tests.add(new Object[]{hdr, read1, false});

        GATKRead read2 = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        read2.setAttribute("tp","blabla");
        SAMReadGroupRecord rg2 = new SAMReadGroupRecord("rg2");
        rg2.setPlatform("ILLUMINA");
        read2.setReadGroup("rg2");
        hdr.addReadGroup(rg2);
        tests.add(new Object[]{hdr, read2, false});

        GATKRead read3 = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        read3.setAttribute("tp",new byte[6]);
        SAMReadGroupRecord rg3 = new SAMReadGroupRecord("rg3");
        rg3.setPlatform("LS454");
        read3.setReadGroup("rg3");
        hdr.addReadGroup(rg3);
        tests.add(new Object[]{hdr, read3, true});

        GATKRead read4 = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        read4.setAttribute("tp",new byte[6]);
        SAMReadGroupRecord rg4 = new SAMReadGroupRecord("rg4");
        rg4.setPlatform("ULTIMA");
        rg4.setAttribute("FO","TGCATGCA");
        read4.setReadGroup("rg4");
        hdr.addReadGroup(rg4);
        tests.add(new Object[]{hdr, read4, true});

        GATKRead read5 = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        read5.setAttribute("tp",new byte[6]);
        SAMReadGroupRecord rg5 = new SAMReadGroupRecord("rg5");
        rg5.setPlatform("LS454");
        rg5.setAttribute("FO","TGCATGCA");
        read5.setReadGroup("rg5");
        hdr.addReadGroup(rg5);
        tests.add(new Object[]{hdr, read5, true});


        return tests.toArray(new Object[][]{});
    }

    @Test (dataProvider = "isFlowPlatform")
    void testIsFlowPlatform(final SAMFileHeader hdr, final GATKRead read, final boolean answer){
        assert(FlowBasedReadUtils.isFlowPlatform(hdr, read) == answer);
    }

    @Test(expectedExceptions = {RuntimeException.class})
    void testMalformedUltimaRGThrowsException(){
        GATKRead read = makeRead(new byte[]{'T','A','G','C','G','A'}, false);
        read.setAttribute("tp",new byte[6]);
        SAMReadGroupRecord rg = new SAMReadGroupRecord("rg");
        rg.setPlatform("ULTIMA");
        read.setReadGroup("rg");
        SAMFileHeader hdr = new SAMFileHeader();
        hdr.addReadGroup(rg);
        FlowBasedReadUtils.isFlowPlatform(hdr, read);
    }


    // ---- tp tag decoding (old tp:B:c and sparse tp:Z + @HD mq) ----

    private static SAMFileHeader tpHeader(final String mq) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
        rg.setPlatform("ULTIMA");
        rg.setFlowOrder("TGCA");
        if (mq != null) {
            header.setAttribute("mq", mq);
        }
        header.addReadGroup(rg);
        return header;
    }

    private static SAMRecord tpRecord(final SAMFileHeader header, final String qual, final Object tp) {
        final SAMRecord rec = new SAMRecord(header);
        rec.setReadName("r1");
        rec.setReadUnmappedFlag(true);
        rec.setReadString("CAGAGCCACCCACG".substring(0, qual.length()));
        rec.setBaseQualityString(qual);
        rec.setAttribute("RG", "rg1");
        if (tp != null) {
            rec.setAttribute("tp", tp);
        }
        return rec;
    }

    @Test
    public void testTpOldFormat() {
        final byte[] tp = {0, 1, 1, 0, 1, -1, -1, 1, 1, -1, 1, 0, 1, 1};
        final SAMRecord rec = tpRecord(tpHeader(null), "DDDD:::*:D:D::", tp);
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(rec, null), tp);
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(new SAMRecordToGATKReadAdapter(rec), rec.getHeader()), tp);
    }

    @Test
    public void testTpSparse() {
        final SAMRecord rec = tpRecord(tpHeader("D"), "DDDD:::*:D:D::", "+--+++++");
        final byte[] expected = {0, 0, 0, 0, 1, -1, -1, 1, 1, 0, 1, 0, 1, 1};
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(rec, null), expected);
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(new SAMRecordToGATKReadAdapter(rec), rec.getHeader()), expected);
    }

    @Test
    public void testTpAbsent() {
        final SAMRecord withMq = tpRecord(tpHeader("D"), "DDDD", null);
        withMq.setAttribute("t0", "DDDD"); // a flow read always carries t0, even when tp is omitted
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(withMq, null), new byte[4]);
        Assert.assertTrue(FlowBasedReadUtils.hasFlowTags(withMq));
        Assert.assertTrue(FlowBasedReadUtils.isFlowPlatform(withMq.getHeader(), new SAMRecordToGATKReadAdapter(withMq)));

        // empty string is also all zeros
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(tpRecord(tpHeader("D"), "DDDD", ""), null), new byte[4]);

        // no tp and no mq: not a tp read
        final SAMRecord noMq = tpRecord(tpHeader(null), "DDDD", null);
        Assert.assertNull(FlowBasedReadUtils.getTpValues(noMq, null));
        Assert.assertFalse(FlowBasedReadUtils.hasFlowTags(noMq));
    }

    @Test
    public void testTpBoundaryAndZeroChar() {
        // mq='@' (Q31): Q30 ('?') < mq consumes a char, Q31 ('@') and Q35 ('D') do not; '0' decodes as 0
        final SAMRecord rec = tpRecord(tpHeader("@"), "?@D?", "+0");
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(rec, null), new byte[] {1, 0, 0, 0});
        // all QUAL >= mq, no tp: all zeros
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(tpRecord(tpHeader("@"), "@DD@", null), null), new byte[4]);
        // Q35 base with mq='E' (Q36) consumes a char
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(tpRecord(tpHeader("E"), "DD", "-+"), null), new byte[] {-1, 1});
    }

    @Test
    public void testTpAbsentWithLowQual() {
        // absent tp means all zeros even when some bases are below mq ('?' = Q30 < '@' = Q31)
        final SAMRecord rec = tpRecord(tpHeader("@"), "?D", null);
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(rec, null), new byte[2]);
    }

    @Test
    public void testTpSparseHardClip() {
        // mq='D': low bases are idx 1,2,4 -> tp "+-+"
        final SAMRecord rec = tpRecord(tpHeader("D"), "D::D:", "+-+");
        final SAMRecordToGATKReadAdapter read = new SAMRecordToGATKReadAdapter(rec);
        // keep bases 2..4 (clip the first two): low bases idx 2,4 -> "-+"
        read.hardClipAttributes(2, 3, 5);
        Assert.assertEquals(rec.getAttribute("tp"), "-+");
        rec.setBaseQualities(java.util.Arrays.copyOfRange(rec.getBaseQualities(), 2, 5));
        rec.setReadBases(java.util.Arrays.copyOfRange(rec.getReadBases(), 2, 5));
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(rec, null), new byte[] {-1, 0, 1});
    }

    @Test
    public void testTpSparseHardClipBothEnds() {
        final SAMRecord rec = tpRecord(tpHeader("D"), "D::D:", "+-+");
        new SAMRecordToGATKReadAdapter(rec).hardClipAttributes(1, 2, 5);
        Assert.assertEquals(rec.getAttribute("tp"), "+-");
    }

    @Test
    public void testFlowBasedReadFromGatkReadSparseTp() {
        final SAMFileHeader header = tpHeader("D");
        final SAMRecord rec = tpRecord(header, "DDDDD::DDDDDDD", "+-");
        rec.setAttribute("t0", "DDDDDDDDDDDDDD");
        rec.setCigarString("14M");
        final FlowBasedArgumentCollection fbargs = new FlowBasedArgumentCollection();
        Assert.assertNotNull(new FlowBasedRead(new SAMRecordToGATKReadAdapter(rec), "TGCA", 12, fbargs));
        // tp omitted
        final SAMRecord absent = tpRecord(header, "DDDDD::DDDDDDD", null);
        absent.setAttribute("t0", "DDDDDDDDDDDDDD");
        absent.setCigarString("14M");
        Assert.assertNotNull(new FlowBasedRead(new SAMRecordToGATKReadAdapter(absent), "TGCA", 12, fbargs));
    }

    private static SAMRecord mappedSparseRecord(final SAMFileHeader header) {
        // Copilot's example: mq=D, QUAL=D::D, tp=+-, clip the first two (soft clipped) bases
        final SAMRecord rec = new SAMRecord(header);
        rec.setReadName("r1");
        rec.setReferenceName("chr1");
        rec.setAlignmentStart(100);
        rec.setCigarString("2S2M");
        rec.setReadString("CAGA");
        rec.setBaseQualityString("D::D");
        rec.setAttribute("RG", "rg1");
        rec.setAttribute("tp", "+-");
        return rec;
    }

    private static SAMFileHeader mappedTpHeader() {
        final SAMFileHeader header = tpHeader("D");
        header.addSequence(new SAMSequenceRecord("chr1", 1000));
        return header;
    }

    @Test
    public void testTpSparseReadClipperSoftClipped() {
        final SAMFileHeader header = mappedTpHeader();
        final GATKRead clipped = org.broadinstitute.hellbender.utils.clipping.ReadClipper.hardClipSoftClippedBases(
                new SAMRecordToGATKReadAdapter(mappedSparseRecord(header)));
        Assert.assertEquals(clipped.getLength(), 2);
        Assert.assertEquals(clipped.getBaseQualities(), new byte[] {25, 35});
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(clipped, header), new byte[] {-1, 0});
    }

    @Test(expectedExceptions = GATKException.class, expectedExceptionsMessageRegExp = ".*@HD mq.*")
    public void testTpSparseReadClipperHeaderless() {
        // record without a header (e.g. Spark source): mq is unknown, so clipping must fail clearly
        final SAMRecord rec = mappedSparseRecord(mappedTpHeader());
        rec.setHeaderStrict(null);
        org.broadinstitute.hellbender.utils.clipping.ReadClipper.hardClipSoftClippedBases(new SAMRecordToGATKReadAdapter(rec));
    }

    @Test
    public void testTpSparseReadClipperHeaderRestored() {
        final SAMFileHeader header = mappedTpHeader();
        final SAMRecord rec = mappedSparseRecord(header);
        rec.setHeaderStrict(null);
        rec.setHeaderStrict(header); // what ReadUtils.restoreHeaderIfNecessary does
        final GATKRead clipped = org.broadinstitute.hellbender.utils.clipping.ReadClipper.hardClipSoftClippedBases(
                new SAMRecordToGATKReadAdapter(rec));
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(clipped, header), new byte[] {-1, 0});
    }

    @Test
    public void testFlowBasedReadHeaderlessSparseTp() {
        // headerless read (e.g. Spark source): fails without mq, works once the header is restored
        final SAMFileHeader header = tpHeader("D");
        final SAMRecord rec = tpRecord(header, "DDDDD::DDDDDDD", "+-");
        rec.setAttribute("t0", "DDDDDDDDDDDDDD");
        rec.setCigarString("14M");
        rec.setHeaderStrict(null);
        final GATKRead read = new SAMRecordToGATKReadAdapter(rec);
        final FlowBasedArgumentCollection fbargs = new FlowBasedArgumentCollection();
        try {
            new FlowBasedRead(read, "TGCA", 12, fbargs);
            Assert.fail("expected GATKException for missing @HD mq");
        } catch (GATKException expected) {
            Assert.assertTrue(expected.getMessage().contains("mq"));
        }
        ReadUtils.restoreHeaderIfNecessary(read, header);
        Assert.assertNotNull(new FlowBasedRead(read, "TGCA", 12, fbargs));
    }

    @DataProvider(name = "badTpClip")
    public Object[][] badTpClip() {
        return new Object[][] {
                {"D::", "+", 2, 1},    // too short for the original QUAL, hidden by keeping only the last base
                {"D::", "+-+", 2, 1},  // leftover characters
                {"D::", "x-", 2, 1},   // illegal character that is clipped away
        };
    }

    @Test(dataProvider = "badTpClip", expectedExceptions = GATKException.class)
    public void testTpSparseHardClipValidatesOriginalTag(final String qual, final String tp, final int newStart, final int newLength) {
        final SAMRecord rec = tpRecord(tpHeader("D"), qual, tp);
        new SAMRecordToGATKReadAdapter(rec).hardClipAttributes(newStart, newLength, qual.length());
    }

    @Test
    public void testWellformedFlowBasedFilterHeaderlessSparseTp() {
        // the composed filter must hand its header to the nested tp filters, since a headerless read cannot supply mq
        final SAMFileHeader header = tpHeader("D");
        header.addSequence(new SAMSequenceRecord("chr1", 1000));
        final SAMRecord rec = tpRecord(header, "DDDDD::DDDDDDD", "++");
        rec.setReadUnmappedFlag(false);
        rec.setReferenceName("chr1");
        rec.setAlignmentStart(100);
        rec.setCigarString("14M");
        rec.setMappingQuality(60);
        rec.setAttribute("t0", "DDDDDDDDDDDDDD");
        rec.setHeaderStrict(null);

        final org.broadinstitute.hellbender.engine.filters.flow.WellformedFlowBasedReadFilter filter =
                new org.broadinstitute.hellbender.engine.filters.flow.WellformedFlowBasedReadFilter();
        filter.setHeader(header);
        Assert.assertTrue(filter.test(new SAMRecordToGATKReadAdapter(rec)));
    }

    private static SAMRecordToGATKReadAdapter filterRead(final SAMFileHeader header, final String qual, final String tp) {
        final SAMRecord rec = tpRecord(header, qual, tp);
        rec.setCigarString(rec.getReadLength() + "M");
        return new SAMRecordToGATKReadAdapter(rec);
    }

    @Test
    public void testTpFiltersSparse() {
        final SAMFileHeader header = tpHeader("D");
        final org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeSymetricReadFilter sym =
                new org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeSymetricReadFilter();
        final org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeValidReadFilter valid =
                new org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeValidReadFilter();
        sym.setHeader(header);
        valid.setHeader(header);

        // bases CAGAGCCACCCACG: hmer "CC" is at idx 5-6
        // asymmetric tp on the CC hmer: "+-"
        final GATKRead asym = filterRead(header, "DDDDD::DDDDDDD", "+-");
        Assert.assertFalse(sym.test(asym));
        Assert.assertTrue(valid.test(asym));
        // symmetric tp on the CC hmer: "++" (2+1 = 3 <= maxHmer)
        final GATKRead symmetric = filterRead(header, "DDDDD::DDDDDDD", "++");
        Assert.assertTrue(sym.test(symmetric));
        Assert.assertTrue(valid.test(symmetric));
        // absent tp is all zeros, even with bases below mq
        final GATKRead absent = filterRead(header, "DDDDD::DDDDDDD", null);
        Assert.assertTrue(sym.test(absent));
        Assert.assertTrue(valid.test(absent));
        // hmer length + tp out of range: CC with "++" and maxHmer=2
        valid.maxHmer = 2;
        Assert.assertFalse(valid.test(symmetric));
    }

    @DataProvider(name = "badTp")
    public Object[][] badTp() {
        return new Object[][] {
                {"D", "D::", "+"},      // too short
                {"D", "D::", "+-+"},    // leftover
                {"D", "D::", "+x"},     // bad character
                {null, "D::", "+-"},    // tp:Z without mq
                {"35", "D::", "+-"},    // integer mq is invalid
                {"", "D::", "+-"},      // empty mq
        };
    }

    @Test(dataProvider = "badTp", expectedExceptions = GATKException.class)
    public void testTpInvalid(final String mq, final String qual, final String tp) {
        FlowBasedReadUtils.getTpValues(tpRecord(tpHeader(mq), qual, tp), null);
    }

    // ---- real 5.6 Sammer slice (testdata_v3, @HD mq:@): needs a reference, skipped if it is not available ----
    @Test
    public void testTpRealSlice() throws java.io.IOException {
        final String refPath = System.getProperty("tp.test.reference", "/data/ref/Homo_sapiens_assembly38.fasta");
        if (!new File(refPath).exists()) {
            throw new org.testng.SkipException("reference not available: " + refPath);
        }
        final File dir = new File(packageRootTestDir + "utils/read/flow/tp_v3");
        final List<String[]> expected = new ArrayList<>();
        for (final String line : java.nio.file.Files.readAllLines(new File(dir, "real_5_6_chr20.expected.tsv").toPath())) {
            final String[] f = line.split("\t", -1);
            expected.add(new String[] {f[0], f[3]});
        }
        int n = 0;
        try (final SamReader reader = SamReaderFactory.makeDefault().referenceSequence(new File(refPath))
                .validationStringency(ValidationStringency.SILENT).open(new File(dir, "real_5_6_chr20.cram"))) {
            Assert.assertEquals(reader.getFileHeader().getAttribute("mq"), "@");
            for (final SAMRecord rec : reader) {
                final byte[] tp = FlowBasedReadUtils.getTpValues(rec, reader.getFileHeader());
                final StringBuilder sb = new StringBuilder();
                for (int i = 0; i < tp.length; i++) {
                    sb.append(i > 0 ? "," : "").append(tp[i]);
                }
                Assert.assertEquals(rec.getReadName(), expected.get(n)[0]);
                Assert.assertEquals(sb.toString(), expected.get(n)[1], rec.getReadName());
                n++;
            }
        }
        Assert.assertEquals(n, expected.size());
    }
}
