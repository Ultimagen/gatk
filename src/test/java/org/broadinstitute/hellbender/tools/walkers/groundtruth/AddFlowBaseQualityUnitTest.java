package org.broadinstitute.hellbender.tools.walkers.groundtruth;

import htsjdk.samtools.*;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.utils.read.FlowBasedReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import org.testng.Assert;
import org.testng.annotations.Test;

public class AddFlowBaseQualityUnitTest extends GATKBaseTest {

    @Test
    public void testReplaceQualityModeKeepsSparseTpDecodable() {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
        rg.setPlatform("ULTIMA");
        rg.setFlowOrder("TGCA");
        header.addReadGroup(rg);
        header.setAttribute("mq", "D");

        final SAMRecord rec = new SAMRecord(header);
        rec.setReadName("r1");
        rec.setReadUnmappedFlag(true);
        rec.setReadString("CAGAGCCACCCACG");
        rec.setBaseQualityString("DDDDD::DDDDDDD");
        rec.setAttribute("RG", "rg1");
        rec.setAttribute("tp", "+-");
        rec.setAttribute("t0", "DDDDDDDDDDDDDD");
        final GATKRead read = new SAMRecordToGATKReadAdapter(rec);
        final byte[] expectedTp = {0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0};
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(read, header), expectedTp);

        final AddFlowBaseQuality tool = new AddFlowBaseQuality();
        tool.replaceQualityMode = true;
        tool.fbargs.keepBoundaryFlows = true;
        tool.addBaseQuality(read, header);

        // QUAL was replaced; tp must still decode to the same per-base values
        Assert.assertNotEquals(read.getBaseQualities(), SAMUtils.fastqToPhred("DDDDD::DDDDDDD"));
        Assert.assertEquals(FlowBasedReadUtils.getTpValues(read, header), expectedTp);
    }
}
