rule retain_unsimplified_subgraph:
    input:
        raw_gfa=f"c7_graph_construction/subgraph/subgraph_{{id}}/{config['prefix']}_subgraph_{{id}}.seqwish.smoothxg.gfaffix.gfa"
    output:
        graph_gfa=f"c7_graph_construction/subgraph/subgraph_{{id}}/{config['prefix']}_subgraph_{{id}}.seqwish.smoothxg.gfaffix.ml_filter.variant_project.gfaffix.gfa"
    shell:
        """
        vg convert -g {input.raw_gfa} - | vg mod -X 1024 - | vg view - > {output.graph_gfa}
        """
