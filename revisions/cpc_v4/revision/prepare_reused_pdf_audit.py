from pathlib import Path
R=Path(__file__).resolve().parents[1]
s=(R/'revision/audit_pointwise_manuscript.py').read_text(encoding='utf-8').replace('pointwise','reused_results')
s=s.replace('manuscript_v4_reused_results_revision','manuscript_v4_reused_results')
s=s.replace('tmp/pdf_qa_reused_results','tmp/pdf_qa_reused_results_centerline')
s=s.replace("'Discrete Conservative Metrics','Conclusions','687.01884'", "'Discrete Conservative Metrics','Conclusions','687.01884','The released','The temperature comparison','The plotted output time','A separate interface repair','Windward-minus-leeward'")
s=s.replace("assert '10.3000' in text and '287.05' in text", "assert '10.3000' in text and '287.05' in text\nassert '18.42' not in text and '74.40' in text\nassert '2.6%' in text and '0.8%' in text and 'Kopriva' in text\nassert '39 checks' in text and '45-frame' in text")
(R/'revision/audit_reused_results_manuscript.py').write_text(s,encoding='utf-8')
