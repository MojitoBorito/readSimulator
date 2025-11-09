package com.example;

import com.example.GTFreader.Exon;
import com.example.GTFreader.Transcript;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;

public class ReadFastaSeq {
    private final String indexFile;
    private final String fastaFile;
    private final HashMap<String, FastaIndex> index = new HashMap<>(); //chr to fasta index map
    private final HashMap<String, Integer> chrIndex = new HashMap<>(); //chr to fasta position map for sorting transcripts

    private final Comparator<Transcript> chrExonComparator = (a, b) -> {
        Integer orderA = chrIndex.getOrDefault(a.getChr(), Integer.MAX_VALUE);
        Integer orderB = chrIndex.getOrDefault(b.getChr(), Integer.MAX_VALUE);
        if (!orderA.equals(orderB)) {
            return orderA.compareTo(orderB);
        }
        int startA = a.getExonVec().isEmpty() ? Integer.MAX_VALUE : a.getExonVec().getFirst().getStart();
        int startB = b.getExonVec().isEmpty() ? Integer.MAX_VALUE : b.getExonVec().getFirst().getStart();
        return Integer.compare(startA, startB);
    };

    public ReadFastaSeq(String indexFile, String fastaFile) throws IOException {
        this.indexFile = indexFile;
        this.fastaFile = fastaFile;
        parseIndex();
    }

    public void getSequences(ArrayList<Transcript> transcripts) throws IOException {
        transcripts.sort(chrExonComparator);
        try (RandomAccessFile raf = new RandomAccessFile(fastaFile, "r")) {
            for (Transcript t : transcripts) {
                getSequenceTranscript(t, raf);
            }
        }catch (IOException e) {
            e.printStackTrace();
        }
    }

    public void getSequenceTranscript(Transcript transcript, RandomAccessFile raf) throws IOException {
        int totalLength = 0;
        for (Exon exon : transcript.getExonVec()) {
            totalLength += (exon.getEnd() - exon.getStart() + 1);
        }
        if (totalLength == 0) {
            transcript.setSequence("");
            return;
        }
        byte[] sequence = new byte[totalLength];
        int seqStart = 0;
        for (Exon exon : transcript.getExonVec()) {
            int exonLen = exon.getEnd() - exon.getStart() + 1;
            getSequenceExon(exon, raf, sequence, seqStart, exonLen);
            seqStart += exonLen;
        }
        if (transcript.getStrand() == '-') {
            reverseComplement(sequence, totalLength);
        }

        transcript.setSequence(new String(sequence, 0, totalLength));
    }

    public void getSequenceExon(Exon exon, RandomAccessFile raf, byte[] sequence, int seqStart, int exonLength) throws IOException {
        FastaIndex index1 = this.index.get(exon.getChr());
        int startPos = exon.getStart() - 1;
        int endPos = exon.getEnd() - 1;
        long startLines = startPos / index1.lineBases;
        long startOffset = index1.offset + (startLines * index1.lineWidth) + (startPos % index1.lineBases);

        long endLines = endPos / index1.lineBases;
        long endOffset = index1.offset + (endLines * index1.lineWidth) + (endPos % index1.lineBases);

        long bytesToRead = endOffset - startOffset + 1;
        raf.seek(startOffset);
        byte[] buffer = new byte[(int) bytesToRead];
        raf.readFully(buffer);
        removeNewLines(buffer, buffer.length, sequence, seqStart, exonLength);
    }
    public void removeNewLines(byte[] buffer, int length, byte[] sequence, int seqStart, int exonLength) {
        int writePos = seqStart;
        for (int i = 0; i < length && (writePos - seqStart) < exonLength; i++) {
            byte b = buffer[i];
            if (b != '\n' && b != '\r') {
                sequence[writePos++] = b;
            }
        }
    }

    public void reverseComplement(byte[] seq, int length) {
        for (int i = 0; i < length / 2; i++) {
            int j = length - 1 - i;
            byte temp = complement(seq[i]);
            seq[i] = complement(seq[j]);
            seq[j] = temp;
        }
        if (length % 2 == 1) {
            seq[length / 2] = complement(seq[length / 2]);
        }
    }

    public byte complement(byte base) {
        return switch (base) {
            case 'A', 'a' -> (byte)'T';
            case 'T', 't' -> (byte)'A';
            case 'G', 'g' -> (byte)'C';
            case 'C', 'c' -> (byte)'G';
            default -> base;
        };
    }

    public void parseIndex() throws IOException {
        BufferedReader reader = new BufferedReader(new FileReader(this.indexFile));
        String line;
        String[] fields;
        String chr;
        long length;
        long offset;
        int lineBases;
        int lineWidth;
        int chrPosition = 0;
        while((line = reader.readLine()) != null){
            fields = line.split("\t", 5);
            if (fields.length < 5) {
                continue;
            }
            chr = fields[0];
            length = Long.parseLong(fields[1]);
            offset = Long.parseLong(fields[2]);
            lineBases = Integer.parseInt(fields[3]);
            lineWidth = Integer.parseInt(fields[4]);
            index.put(chr, new FastaIndex(length, offset, lineBases, lineWidth));
            chrIndex.put(chr, chrPosition);
            chrPosition++;
        }
        reader.close();
    }

}
