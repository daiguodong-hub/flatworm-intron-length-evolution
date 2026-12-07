#!/usr/bin/env python
# Compatible with Python 2.7 + NumPy (used for AF3 mmCIF coordinate analysis).
from __future__ import print_function
import argparse, csv, json, os
import numpy as np

def parse_cif(path):
    residues = {}
    for line in open(path, 'r'):
        if not line.startswith('ATOM '): continue
        f = line.split()
        if len(f) < 18 or f[6] != 'A': continue
        try:
            ri = int(f[8]); xyz = np.array([float(f[10]), float(f[11]), float(f[12])])
            b = float(f[14]); atom = f[3]; resname = f[5]; element = f[2]
        except (ValueError, IndexError): continue
        residues.setdefault(ri, {})[atom] = (xyz, b, resname, element)
    ca = {}
    for ri, atoms in residues.items():
        if 'CA' in atoms: ca[ri] = atoms['CA']
    return residues, ca

def kabsch(a, b, ids):
    p = np.array([a[i][0] for i in ids]); q = np.array([b[i][0] for i in ids])
    pc = p.mean(0); qc = q.mean(0)
    u, s, vt = np.linalg.svd(np.dot((q-qc).T, p-pc))
    r = np.dot(u, vt)
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1
        r = np.dot(u, vt)
    t = pc - np.dot(qc, r)
    return r, t

def calc_rms(a, b, fit_ids, eval_ids):
    r, t = kabsch(a, b, fit_ids)
    sq = [np.sum((a[i][0] - (np.dot(b[i][0], r) + t))**2) for i in eval_ids]
    return float(np.sqrt(np.mean(sq))), r, t

def write_tsv(path, header, rows):
    f = open(path, 'wb'); w = csv.writer(f, delimiter='\t'); w.writerow(header)
    for row in rows: w.writerow(row)
    f.close()

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--i-dir', default='.')
    p.add_argument('--l-dir', default='.')
    p.add_argument('--i-prefix', default='I')
    p.add_argument('--l-prefix', default='L')
    p.add_argument('--outdir', default='.')
    args = p.parse_args()
    if not os.path.isdir(args.outdir): os.makedirs(args.outdir)
    models = {'I': [], 'L': []}; summaries = []
    for state, folder, prefix in [('I', args.i_dir, args.i_prefix), ('L', args.l_dir, args.l_prefix)]:
        for j in range(5):
            cif = os.path.join(folder, '%s_model_%d.cif' % (prefix, j))
            summary_path = os.path.join(folder, '%s_summary_confidences_%d.json' % (prefix, j))
            structures, ca = parse_cif(cif)
            summary = json.load(open(summary_path))
            models[state].append((structures, ca, summary))
            site = ca[1028]
            local_ids = range(1018, 1039)
            summaries.append([state, j, len(ca), summary.get('ranking_score'), summary.get('ptm'),
                              summary.get('fraction_disordered'), site[2], site[1],
                              np.mean([ca[k][1] for k in local_ids]),
                              np.mean([ca[k][1] for k in range(1023, 1034)])])
    write_tsv(os.path.join(args.outdir, 'Figure6_AF3_model_confidence.tsv'),
              ['State','Model_index','CA_residues','Ranking_score','pTM','Fraction_disordered','Residue_1028','pLDDT_1028','Mean_pLDDT_1018_1038','Mean_pLDDT_1023_1033'], summaries)

    pair_rows = []
    for sa, sb in [('I','I'), ('L','L'), ('I','L')]:
        if sa == sb: pairs = [(i,j,models[sa][i],models[sb][j]) for i in range(5) for j in range(i+1,5)]
        else: pairs = [(i,j,models[sa][i],models[sb][j]) for i in range(5) for j in range(5)]
        for i,j,ma,mb in pairs:
            ca, cb = ma[1], mb[1]
            common = sorted(set(ca).intersection(cb))
            fit = [k for k in common if ca[k][1] >= 70 and cb[k][1] >= 70]
            local = [k for k in common if 1018 <= k <= 1038]
            lr, r, t = calc_rms(ca, cb, fit, local)
            gr, _, _ = calc_rms(ca, cb, fit, fit)
            pair_rows.append([sa, i, sb, j, len(fit), gr, lr])
    write_tsv(os.path.join(args.outdir, 'Figure6_AF3_local_RMSD_pairwise.tsv'),
              ['State_A','Model_A','State_B','Model_B','High_confidence_CA_fit_N','Global_CA_RMSD_A','Local_CA_RMSD_1018_1038_A'], pair_rows)

    # Representative model 1: superpose L on I using well-confident C-alpha atoms.
    si, cai, _ = models['I'][1]; sl, cal, _ = models['L'][1]
    fit = [k for k in sorted(set(cai).intersection(cal)) if cai[k][1] >= 70 and cal[k][1] >= 70]
    local = list(range(1018,1039))
    rms_local, r, t = calc_rms(cai, cal, fit, local)
    rms_global, _, _ = calc_rms(cai, cal, fit, fit)
    ca_rows=[]
    for k in sorted(cai):
        xyz_i=cai[k][0]; xyz_l=np.dot(cal[k][0],r)+t
        ca_rows.append([k,cai[k][2],cai[k][1],cal[k][2],cal[k][1],
                        xyz_i[0],xyz_i[1],xyz_i[2],xyz_l[0],xyz_l[1],xyz_l[2],
                        float(np.linalg.norm(xyz_i-xyz_l))])
    write_tsv(os.path.join(args.outdir, 'Figure6_AF3_model1_superposed_CA.tsv'),
              ['Residue','I_resname','I_pLDDT','L_resname','L_pLDDT','I_x','I_y','I_z','L_x','L_y','L_z','CA_displacement_A'], ca_rows)
    atom_rows=[]
    for state, st, rot, trans in [('I',si,np.eye(3),np.zeros(3)),('L',sl,r,t)]:
        for resid in range(1023,1034):
            for atom, item in st[resid].items():
                xyz,b,resname,element=item
                if element.upper() == 'H': continue
                q=np.dot(xyz,rot)+trans
                atom_rows.append([state,resid,resname,atom,element,b,q[0],q[1],q[2]])
    write_tsv(os.path.join(args.outdir, 'Figure6_AF3_model1_local_atoms.tsv'),
              ['State','Residue','Residue_name','Atom','Element','pLDDT','x','y','z'], atom_rows)
    with open(os.path.join(args.outdir,'Figure6_AF3_model1_summary.tsv'),'wb') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(['Metric','Value'])
        w.writerow(['High_confidence_CA_fit_residues_pLDDT_ge_70',len(fit)])
        w.writerow(['Global_CA_RMSD_after_superposition_A',rms_global])
        w.writerow(['Local_CA_RMSD_residues_1018_1038_A',rms_local])
        w.writerow(['Site_human_coordinate_1066_maps_to_EgG3_residue',1028])
    print('Wrote AF3 model confidence, pairwise RMSD, and representative model coordinate tables to', args.outdir)

if __name__ == '__main__': main()
