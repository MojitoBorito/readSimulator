package com.example.GTFparser;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;


public class GTF {
    String filePath;
    HashMap<String,Gene> genes;

    public GTF(String filePath){
        this.filePath = filePath;
        this.genes = new HashMap<>();
    }

    public void parseGTF() throws IOException {
        int gene_num = 0;
        int cds_num = 0;
        int transcript_num = 0;
        BufferedReader gtf = new BufferedReader(new FileReader(filePath), 65536);
        String line;
        String[] fields;
        while((line = gtf.readLine()) != null){
            if (line.startsWith("#")) continue;
            fields = line.split("\t");
            switch (fields[2]){
                case "gene" -> {
                    parseGene(fields);
                    gene_num++;
                }
                case "transcript" -> {
                    parseTranscript(fields);
                    transcript_num++;
                }
                case "CDS" -> {
                    parseCDS(fields);
                    cds_num++;
                }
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

    public void parseCDS(String[] fields){
        String chr =  fields[0];
        int start = Integer.parseInt(fields[3]);
        int end = Integer.parseInt(fields[4]);
        char strand = fields[6].charAt(0);
        String geneID = extractParam(fields[fields.length-1], "gene_id");
        String transcript_id = extractParam(fields[fields.length-1], "transcript_id");
        String proteinID = extractParam(fields[fields.length-1], "protein_id");
        String geneName = extractParam(fields[fields.length-1], "gene_name");
        if (proteinID == null){
            proteinID = extractParam(fields[fields.length-1], "ccdsid");
        }
        if (proteinID == null){
            proteinID = extractParam(fields[fields.length-1], "ccds_id");
        }if(proteinID == null) return;
        Gene gene = this.genes.computeIfAbsent(geneID, k -> new Gene(k, geneName, chr, strand));
        Transcript transcript = gene.addTranscript(transcript_id);
        CDS cds = new CDS(geneID, transcript_id, proteinID, start, end, strand, chr);
        gene.numCDS.add(proteinID);
        transcript.appendCDS(cds);
        //System.out.println(cds);
    }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        for (Gene gene: this.genes.values()){
            sb.append("gene_id: ").append(gene.geneID).append("\t").append("num_trans: ").append(gene.getAnnotatedTranscripts()).append("\t").append("num_cds: ").append(gene.getAnnotatedCDS()).append("\n");
            for (Transcript transcript: gene.transcripts.values()){
                sb.append("transcript_id: ").append(transcript.transcriptID).append("\t").append("num_cds: ").append(transcript.cdsVec.size()).append("\n");
                for (CDS cds: transcript.cdsVec){
                    sb.append("cds_protein_id: ").append(cds.proteinID).append("\n");
                }
            }
        }
        return sb.toString();
    }

    public HashMap<String, Gene> getGenes() {
        return genes;
    }
}
