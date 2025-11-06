package com.example;


import com.example.GTFparser.GTF;
import com.example.GTFparser.Gene;

import java.io.IOException;

public class Main {
    static void main() throws IOException {
        GTF gtf = new GTF("/home/mojito/Desktop/Projects/Data/Homo_sapiens.GRCh38.90.gtf");
        gtf.parseGTF();
        for (Gene gene : gtf.getGenes().values()){
            System.out.println(gene);
        }
    }
}
