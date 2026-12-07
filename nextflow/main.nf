nextflow.enable.types = true


process blastn {
    container "${projectDir}/images/powb-blast.sif"
    
    input:
        cols: String
        record( query: Path, asmid: String, subj: Path )
    
    output:
        record( asmid: asmid, blout: file("blastn_${asmid}.tsv") )
    
    script:
        """gunzip -c $subj |                    \
           blastn -evalue  0.01                 \
                  -outfmt  "6 ${cols}"          \
                  -query   $query               \
                  -subject -                    \
                  -out     blastn_${asmid}.tsv
        """
}

process filtres {
    container "${projectDir}/images/powb-python.sif"
    
    input:
        cols: String
        qcovs: Integer
        record( asmid: String, blout: Path )
    
    output:
        file("filter_${asmid}.tsv")
    
    script:
        """filter.py                       \
           --qcovs   ${qcovs}              \
           --cols   "${cols}"              \
           --input   $blout                \
           --output  filter_${asmid}.tsv
        """
}

process mlst {
    container "${projectDir}/images/powb-python.sif"
        
    input:
        record( asmid: String, flout: Path )
        alleles: Path
        bigsdb: Path
    
    output:
        file("mlst_${asmid}.tsv")
        
    script:
        """mlst.py                       \
           --asmid   ${asmid}              \
           --allelesdb ${alleles}            \
           --mlstdb  ${bigsdb}            \
           --alleles   $flout                \
           --output  mlst_${asmid}.tsv
        """
    

}

process mergeres {
    input:
        paths: List<Path>
    
    output:
        file('merged.tsv')
    
    exec:
       def merged = task.workDir.resolve('merged.tsv')
        
        def header = paths.first().readLines().first()
        merged << header + '\n'
        
        paths.each { path ->
            def lines = path.readLines()
            if ( lines.size() > 1 ) {
                merged << lines.tail().join('\n') + '\n'
            }
        }
}

process uniq{
    container "${projectDir}/images/powb-python.sif"
    
    input:
        path: Path
    
    output:
       file("unique.fna")
    
    script:
        """unique.py                       \
           --input   $path                 \
           --output  unique.fna
        """
}

process tree{
    container "${projectDir}/images/powb-python.sif"
    
    input:
        mlst_out: Path
        seq_out: Path
    
    output:
       record( newick: file("tree.newick"), tree: file("tree.png") )
    
    script:
        """tree.py                       \
           --mlst   $mlst_out            \
           --seqs    $seq_out             \
           --outtree tree.newick         \
           --outvis tree.png             \
        """
}

workflow {
    main:
        def cols = 'qseqid qlen sseqid length qcovs pident evalue sseq'
        
        col_ch = channel.value(cols)
        cov_ch = channel.value(params.qcovs)
        q_ch   = channel.fromPath(params.query)
        s_ch   = channel.fromPath(params.genomesDir + "/*.fna.gz")
        
        asm_s_ch = s_ch.map { path ->
            def asmid = (path.name =~ /(.+)\.fna/)[0][1]
            record( asmid: asmid, subj: path )
        }
        in_ch = q_ch.combine(asm_s_ch)
        .map { query, rec ->
            record( query: query, asmid: rec.asmid, subj: rec.subj )
        }
        
        blout_ch = blastn(col_ch, in_ch).filter { rec -> rec.blout.size() > 0 }
        fout_ch  = filtres(col_ch, cov_ch, blout_ch)

        //modyfikowanie kanału wyjśćiowego filtres (file("filter_${asmid}.tsv")), tak żeby mógł zostać przyjęty przyez proces mlst, który jako pierwszy argument ma przyjmować record( asmid: String, flout: Path )
        fout_map_ch = fout_ch.map { path ->
            def asmid = (path.name =~ /filter_(.+)\.tsv/)[0][1]
            record( asmid: asmid, flout: path )
        }

        //przekazywanie pozostałych argumentów wejściowych do mlst jako kanały, które będą mogły być wykorzystane dla każdego asmid
        al_db_ch = channel.value(file("${projectDir}/input/alleles.fna"))
        bg_db_ch = channel.value(file("${projectDir}/input/bigsdb.tsv"))
        
        mlst_ch = mlst(fout_map_ch, al_db_ch, bg_db_ch )
        
        merge_ch = mergeres( mlst_ch.collect().map{ it -> it.toList() } )
        
        uniq_ch = uniq(merge_ch)
        
        tree_ch = tree(merge_ch,uniq_ch)
        
        publish:
            //kanały z których wyjścia publikujemy
            tree = tree_ch
            merged = merge_ch
           
}

output {
    //zapisywanie końcowych rezultatów do dwóch osobnych folderów
    tree {
        path 'tree'
        mode 'rellink'
    }
    merged {
        path 'merged'
        mode 'rellink'
    }
}




