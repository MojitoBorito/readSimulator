package com.example.GTFreader;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;


public class Genome {
    String filePath;
    HashMap<String,Gene> genes;

    public Genome(String filePath){
        this.filePath = filePath;
        this.genes = new HashMap<>();
    }

    public void parseGTF() throws IOException {
        BufferedReader gtf = new BufferedReader(new FileReader(filePath), 65536);
        String line;
        String[] fields;
        while((line = gtf.readLine()) != null){
            if (line.startsWith("#")) continue;
            fields = line.split("\t");
            switch (fields[2]){
                case "gene" -> parseGene(fields);
                case "transcript" -> parseTranscript(fields);
                case "exon" -> parseExon(fields);
            }
        }
        gtf.close();
    }

    public void parseGene(String[] fields){
        String chr =  fields[0];
        int start = Integer.parseInt(fields[3]);
        int end = Integer.parseInt(fields[4]);
        char strand = fields[6].charAt(0);
        String geneID = extractParam(fields[fields.length-1], "gene_id");
        String geneName = extractParam(fields[fields.length-1], "gene_name");
        Gene gene = this.genes.computeIfAbsent(geneID, k -> new Gene(k, geneName, chr, strand));
        setGeneParams(gene, start, end);
        //System.out.println(gene);
    }

    public void setGeneParams(Gene gene, int start, int end){
        gene.setStart(start);
        gene.setEnd(end);
    }

    public static String extractParam(String line, String param) {
        int start = line.indexOf(param + " \"");
        if (start == -1) return null;
        start += param.length() + 2;
        int end = line.indexOf('"', start);
        return end != -1 ? line.substring(start, end) : null;
    }

    public void parseTranscript(String[] fields){
        String chr =  fields[0];
        int start = Integer.parseInt(fields[3]);
        int end = Integer.parseInt(fields[4]);
        char strand = fields[6].charAt(0);
        String geneID = extractParam(fields[fields.length-1], "gene_id");
        String transcriptID = extractParam(fields[fields.length-1], "transcript_id");
        String geneName = extractParam(fields[fields.length-1], "gene_name");
        //String transcriptName = extractParam(fields[fields.length-1], "transcript_name");
        Gene gene = this.genes.computeIfAbsent(geneID, k -> new Gene(k, geneName, chr, strand));
        Transcript transcript = gene.addTranscript(transcriptID);
        setTranscriptParams(transcript, start, end);
        //System.out.println(transcript);
    }

    public void setTranscriptParams(Transcript transcript, int start, int end){
        transcript.setStart(start);
        transcript.setEnd(end);
    }

    public void parseExon(String[] fields){
        String chr =  fields[0];
        int start = Integer.parseInt(fields[3]);
        int end = Integer.parseInt(fields[4]);
        char strand = fields[6].charAt(0);
        String geneID = extractParam(fields[fields.length-1], "gene_id");
        String transcript_id = extractParam(fields[fields.length-1], "transcript_id");
        String geneName = extractParam(fields[fields.length-1], "gene_name");
        Gene gene = this.genes.computeIfAbsent(geneID, k -> new Gene(k, geneName, chr, strand));
        Transcript transcript = gene.addTranscript(transcript_id);
        Exon exon = new Exon(start, end, strand, chr);
        transcript.appendExon(exon);
        //System.out.println(cds);
    }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        for (Gene gene: this.genes.values()){
            sb.append("gene_id: ").append(gene.geneID).append("\t").append("num_trans: ").append(gene.getAnnotatedTranscripts()).append("\t").append("num_cds: ").append(gene.getAnnotatedCDS()).append("\n");
            for (Transcript transcript: gene.transcripts.values()){
                sb.append("transcript_id: ").append(transcript.transcriptID).append("\t").append("num_cds: ").append(transcript.exonVec.size()).append("\n");
                for (Exon exon: transcript.exonVec){
                    sb.append("exon").append("\n");
                }
            }
        }
        return sb.toString();
    }

    public HashMap<String, Gene> getGenes() {
        return genes;
    }
}
