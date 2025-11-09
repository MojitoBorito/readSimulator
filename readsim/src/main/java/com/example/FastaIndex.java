package com.example;

public class FastaIndex {
    long length;
    long offset;
    int lineBases;
    int lineWidth;

    public FastaIndex(long length, long offset, int lineBases, int lineWidth) {
        this.length = length;
        this.offset = offset;
        this.lineBases = lineBases;
        this.lineWidth = lineWidth;
    }
}
