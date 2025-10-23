import os
import sys
from pathlib import Path

# Add project root to Python path
project_root = str(Path(__file__).parent.parent.parent)
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from workflow.scripts.exec_chai1 import run


if __name__ == "__main__":

    # pdb_id = "8rni"
    # target_sequence = 'GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDQETRNVKAQSQTDRVDLGTLRGYYNQSEAGSHTIQIMYGCDVGSDGRFLRGYRQDAYDGKDYIALNEDLRSWTAADMAAQITKRKWEAAHEAEQLRAYLDGTCVEWLRRYLENGKETLQRTDPPKTHMTHHPISDHEATLRCWALGFYPAEITLTWQRDGEDTLTDTELVETRPAGDGTFQKWAAVVVPSGEEQRYTCHVQHEGLPKPLTLRWELS'
    # binder_sequence = 'VVVGAVGVGK'

    # pdb_id = '8sm5'
    # target_sequence = 'AYSTREILLALCIRDSRVHGNGTLHPVLELAARETPLRLSPEDTVVLRYHVLLEEIIERNSETFTETWNRFITHTEHVDLDFNSVFLEIFHRGDPSLGRALAWMAWCMHACRTLCCNQSTPYYVVDLSVRGMLEASEGLDGWIHQQGGWSTLIEDN'
    # binder_sequence = 'DIIRNIARHLAQVGDSMD'

    pdb_id = '4u6y'
    target_sequence = 'GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRT'
    binder_sequence = 'FLNKDLEVDGHFVTM'


    output_dir = f"/home/ubuntu/peptide_design/workflow/tests/validation_results/{pdb_id}/"
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    run(
        target_sequence=target_sequence, 
        binder_sequence=binder_sequence,
        output_dir=output_dir
    )
    
