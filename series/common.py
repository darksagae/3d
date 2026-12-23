CAP = [('I-K-one', 'IK1'), ('I-K-r', 'IKr'), ('I-K-s', 'IKs'), ('I-K-A-C-h', 'IKACh'), ('I-K-u-r', 'IKur'), ('H-E-R-G', 'hERG'),
       ('H-C-N', 'HCN'), ('S-A', 'SA'), ('A-V', 'AV'), ('E-C-G', 'ECG'), ('Q-R-S', 'QRS'), ('Q-T', 'QT'), ('P-R', 'PR'),
       ('I to', 'Ito'), ('W-P-W', 'WPW'), ('S-V-T', 'SVT'), ('C-Y-P', 'CYP'), ('N-A-P-A', 'NAPA'), ('A-N-A', 'ANA'),
       ('S-L-E', 'SLE'), ('G-I', 'GI'), ('I-V', 'IV'), ('C-N-S', 'CNS'), ('c-A-M-P', 'cAMP'), ('P-K-A', 'PKA'),
       ('A-T-P', 'ATP'), ('P-O-T-S', 'POTS'), ('E-R-P', 'ERP'), ('minus ninety millivolts', '−90 mV'),
       ('plus thirty millivolts', '+30 mV'), ('minus ninety', '−90'), ('beta one', 'β1'), ('Beta one', 'β1'),
       ('three-A-four', '3A4'), ('two-D-six', '2D6'), ('A-one', 'A1'), ('M-two', 'M2'), ('I-C-U', 'ICU')]


def cap(s):
    for a, b in CAP:
        s = s.replace(a, b)
    return s
