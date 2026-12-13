# geometry key -> (PDB id, membrane?)  membrane entries are oriented with OPM (opm.phar.umich.edu)
PDB = {
 # cytosol
 'actin_g': ('1J6Z', 0), 'tubulin': ('1JFF', 0), 'gapdh': ('1U8F', 0), 'enolase': ('1TE6', 0), 'aldolase': ('4ALD', 0),
 'pk': ('1A49', 0), 'pgk': ('3PGK', 0), 'tpi': ('8TIM', 0), 'ldh': ('1I10', 0), 'ckb': ('3B6R', 0),
 'hsp90': ('2CG9', 0), 'hsc70': ('4B9Q', 0), 'tric': ('7LUM', 0), 'proteasome': ('5GJR', 0), 'ribosome': ('4UG0', 0),
 'calmodulin': ('1CLL', 0), 'camkii': ('3SOA', 0), 'p1433': ('1QJB', 0), 'ubiquitin': ('1UBQ', 0), 'cofilin': ('1COF', 0),
 'profilin': ('1FIK', 0), 'eef1a': ('1F60', 0), 'cypa': ('2CPL', 0), 'uchl1': ('2ETL', 0), 'ferritin': ('1FHA', 0),
 'synuclein': ('1XQ8', 0), 'trna': ('1EHZ', 0), 'arp23': ('1K8K', 0), 'ankyrin_g': ('4RLV', 0), 'gturc': ('6V6S', 0),
 # nucleus
 'nucleosome': ('1KX5', 0), 'pol2': ('1WCM', 0), 'spliceosome': ('5O9Z', 0), 'importin': ('1QGK', 0), 'hnrnp': ('1UP1', 0),
 'tf': ('1DH3', 0), 'topo2': ('4GFH', 0),
 # membrane
 'nka': ('2ZXE', 1), 'nav': ('6AGF', 1), 'kv': ('2R9R', 1), 'kcnq': ('5VMS', 1), 'k2p': ('3UKM', 1), 'cav': ('5GJV', 1),
 'ampar': ('3KG2', 1), 'nmdar': ('4PE5', 1), 'mglur': ('6N51', 1), 'gpcr': ('3SN6', 1), 'gabaa': ('6D6U', 1), 'pmca': ('6A69', 1),
 'ncx': ('3V5U', 1), 'glut3': ('4ZW9,4PYP,5EQI', 1), 'eaat2': ('5LLU', 1), 'vatpase': ('6VQ6', 1), 'atp_synthase': ('5ARA,5ARE,6ZPO,5FIL,6J5I', 1),
 'respirasome': ('5XTH', 1), 'vdac': ('3EMN', 1), 'tom': ('7CK6', 1), 'ip3r': ('3JAV,6MU2,6DQJ,6MU1,5X9Z', 1), 'ryr': ('5TAL', 1), 'serca': ('1SU4', 1),
 # organelle lumen / matrix / surface
 'cytc': ('1HRC', 0), 'pdh': ('1B5S', 0), 'pdi': ('4EL1', 0), 'calreticulin': ('3POW', 0), 'mtorc1': ('6BCX', 0),
 'hsp60': ('4PJ1', 0), 'mitoribosome': ('3J9M', 0),
 # synapse / motors
 # gap junction, HCN pacemaker channel, aquaporin-4, haemoglobin
 'connexon': ('2ZW3', 1), 'hcn': ('5U6O', 1), 'aqp4': ('3GD8', 1), 'hemoglobin': ('1A3N', 0),
 # dopamine neuron
 'dat': ('4XP1,4M48', 1), 'vmat2': ('8JSW,8THR,8T6A', 1), 'th': ('2XSN', 0), 'aadc': ('1JS3', 0), 'maob': ('2V5Z,1GOS', 1), 'comt': ('3BWM', 0),
 'd2r': ('6CM4', 1), 'd1r': ('7CKW,7JVQ', 1), 'girk2': ('3SYA,4KFM', 1), 'parkin': ('5C1Z', 0), 'pink1': ('6EQI', 0), 'lrrk2': ('7LHW', 0),
 'dj1': ('1P5F', 0), 'gba': ('1OGS', 0), 'syn_fibril': ('6H6B', 0), 'aldh1a1': ('4WJ9', 0),
 # signalling
 'pka': ('2QCS', 0), 'calcineurin': ('1AUI', 0), 'erk': ('2ERK', 0), 'gsk3': ('1H8F', 0), 'cdk5': ('1H4L', 0), 'pp2a': ('2IAE', 0),
 'gprotein': ('1GOT', 0), 'ras': ('5P21', 0), 'ampk': ('4RER', 0), 'pkc': ('3PFQ', 0), 'adcy': ('6R3Q', 1), 'arrestin': ('1G4M', 0),
 # stress, degradation, metabolism
 'sod1': ('2C9V', 0), 'hexokinase': ('1HKB', 0), 'catalase': ('1DGF', 0), 'p97': ('5FTK', 0), 'gs': ('2OJW', 0), 'gad': ('2OKK', 0), 'cathepsin_d': ('1LYA', 0),
 'app_secretase': ('5A63', 1), 'apoe': ('2L7B', 0), 'bdnf': ('1BND', 0), 'ache': ('1B41', 0), 'tdp43': ('4BS2', 0),
 # vesicle cycle
 'nsf': ('3J94', 0), 'munc18': ('3C98', 0), 'syt1': ('5KJ7,2R83', 0), 'dynamin': ('3SNH', 0), 'ap2': ('2VGL', 0), 'munc13': ('5UE8', 0),
 # more channels and transporters
 'nachr': ('2BG9', 1), 'glyr': ('3JAE', 1), 'kcc2': ('6M23', 1), 'bk': ('5TJ6', 1), 'trpv1': ('3J5P', 1), 'asic': ('2QTS', 1), 'p2x': ('4DW1', 1),
 'gat1': ('7SK2', 1), 'kir': ('3SPI', 1), 'sert': ('5I6X', 1), 'piezo': ('6B3R', 1), 'ht3': ('4PIR', 1),
 # mitochondria
 'mcu': ('6O58,6WDN', 1), 'ant': ('1OKC', 1), 'sdh': ('1ZOY', 1), 'cs': ('1CTS', 0), 'sod2': ('1N0J', 0),
 'snare': ('1SFC', 0), 'synapsin': ('1PK8', 0), 'kin_head': ('1BG2', 0),
}
