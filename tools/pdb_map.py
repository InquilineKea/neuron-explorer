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
 'snare': ('1SFC', 0), 'synapsin': ('1PK8', 0), 'kin_head': ('1BG2', 0),
}
