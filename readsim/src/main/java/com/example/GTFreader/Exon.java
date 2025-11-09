package com.example.GTFreader;

public class Exon {
    int start;
    int end;
    char strand;
    String chr;

    public Exon(int start, int end, char strand, String chr){
        this.start = start;
        this.end = end;
        this.strand = strand;
        this.chr = chr;
    }

    public int getStart() {
        return start;
    }

    public int getEnd() {
        return end;
    }

    public String getChr() {
        return chr;
    }

    @Override
    public boolean equals(Object obj) {
        if (obj instanceof Exon){
            return this.start == ((Exon)obj).start && this.end == ((Exon)obj).end &&  this.chr.equals(((Exon)obj).chr);
        }
        return false;
    }

}
