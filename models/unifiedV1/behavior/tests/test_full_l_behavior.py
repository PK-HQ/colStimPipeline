"""Independent all42 dataset, choice-ledger and shared-source tests (no MATLAB)."""
import csv,json,unittest
from pathlib import Path
from collections import Counter,defaultdict
ROOT=Path(__file__).resolve().parents[4]
DATA=ROOT/'outputs/unifiedV1Phase/common-reference-decoder-comparison/dataset'
def read(name):
    with (DATA/name).open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
class FullBehavior(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.obs=read('behaviorObservations.csv');cls.trials=read('behaviorTrials.csv');cls.blocks=read('behaviorBlocks.csv');cls.members=read('behaviorMemberships.csv');cls.provenance=json.loads((DATA/'behaviorDatasetProvenance.json').read_text())
    def test_all42_unique_L_blocks(self):
        self.assertEqual(len(self.blocks),42);self.assertEqual(len({r['Session'] for r in self.blocks}),42);self.assertEqual({r['Chamber'] for r in self.blocks},{'L'})
    def test_cluster_counts(self):self.assertEqual(Counter(int(r['PowerCluster']) for r in self.blocks),{1:9,2:17,3:16})
    def test_exclusion_is_not_present(self):self.assertNotIn('20230811R4',{r['Session'] for r in self.blocks})
    def test_no_duplicate_likelihood_observations_or_trials(self):
        self.assertEqual(len({r['ObservationID'] for r in self.obs}),1188);self.assertEqual(len({r['TrialID'] for r in self.trials}),11801)
    def test_trial_ledger_reconstructs_every_count(self):
        grouped=defaultdict(list)
        for t in self.trials:grouped[t['ObservationID']].append(t)
        for o in self.obs:
            ts=grouped[o['ObservationID']];self.assertEqual(len(ts),int(o['TrialCount']));self.assertEqual(sum(int(t['Correct']) for t in ts),int(o['CorrectCount']));self.assertEqual(sum(int(t['Choice90']) for t in ts),int(o['Choice90Count']))
    def test_count_domains_and_orientation_link(self):
        for o in self.obs:
            n=int(o['TrialCount']);k=int(o['CorrectCount']);q=int(o['Choice90Count']);self.assertGreater(n,0);self.assertTrue(0<=k<=n);self.assertEqual(q,k if int(o['NominalVisualOrientation'])==90 else n-k)
    def test_shared_baselines_are_not_replicated(self):
        m=Counter(r['ObservationID'] for r in self.members)
        shared=[o for o in self.obs if m[o['ObservationID']]>1];self.assertEqual(len(shared),128)
        for o in shared:self.assertEqual(o['Pattern'],'baseline')
        self.assertEqual(sum(int(o['TrialCount']) for o in self.obs),len(self.trials))
    def test_shared_multiple_power_sources_have_primary_owner(self):
        for o in self.obs:
            if '|' in o['MembershipClusters']:self.assertEqual(o['PowerCluster'],'2')
    def test_established_bias_summaries(self):
        expected=[10.555555555555555,19.090336134453782,28.498511904761905]
        for c,mu in enumerate(expected,1):
            v=[float(r['MeanBlockBiasingPP']) for r in self.blocks if int(r['PowerCluster'])==c];self.assertAlmostEqual(sum(v)/len(v),mu,places=10)
    def test_no_neural_or_R_chamber_data(self):
        self.assertTrue(self.provenance['NoNeuralData']);self.assertEqual({r['Chamber'] for r in self.members},{'L'})
        for o in self.obs:self.assertTrue(o['TSSource'].endswith('TS.mat'));self.assertNotIn('DataTrial',o['TSSource'])
    def test_behavior_does_not_drop_imaging_rejected_response(self):
        o=next(o for o in self.obs if '20240126R3TS.mat' in o['TSSource'] and o['SavedCondition']=='12');self.assertEqual(int(o['TrialCount']),10);self.assertEqual(int(o['CorrectCount']),9)
    def test_physical_zero_metadata(self):
        for o in self.obs:
            if float(o['ContrastPercent'])==0:self.assertEqual(o['PhysicalVisualOrientation'],'')
if __name__=='__main__':unittest.main(verbosity=2)
