package com.example.GTFparser;

public class CDS {
    String geneID;
    String transcriptID;
    String proteinID;
    int start;
    int end;
    char strand;
    String chr;

    public CDS(String geneID, String transcriptID, String proteinID, int start, int end, char strand, String chr){
        this.geneID = geneID;
        this.transcriptID = transcriptID;
        this.proteinID = proteinID;
        this.start = start;
        this.end = end;
        this.strand = strand;
        this.chr = chr;
    }

    @Override
    public boolean equals(Object obj) {
        if (obj instanceof CDS){
            return this.transcriptID.equals(((CDS)obj).transcriptID) && this.start == ((CDS)obj).start
                    && this.end == ((CDS)obj).end &&  this.chr.equals(((CDS)obj).chr);
        }
        return false;
    }

    @Override
    public String toString() {
        return "cds_protein_id: "+ this.proteinID+ "\t"+ "gene_id: "+this.geneID+"\t";
    }
}
