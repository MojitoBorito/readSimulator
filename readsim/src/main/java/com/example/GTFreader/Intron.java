package com.example.GTFreader;

import java.util.Objects;

public class Intron {
    int start;
    int end;
    String chr;
    char strand;

    public Intron(int start, int end, String chr,char strand) {
        this.start = start;
        this.end = end + 1;
        this.chr = chr;
        this.strand = strand;
    }

    @Override
    public boolean equals(Object obj) {
        if  (obj instanceof Intron) {
            return this.start == ((Intron) obj).start && this.end == ((Intron) obj).end &&
                    this.chr.equals(((Intron) obj).chr) && this.strand == ((Intron) obj).strand;
        }
        return false;
    }

    @Override
    public int hashCode() {
        return Objects.hash(start, end, chr, strand);
    }
}
