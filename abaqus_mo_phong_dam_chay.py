# -*- coding: utf-8 -*-
# =============================================================================
#  abaqus_mo_phong_dam_chay.py
#  Mo phong truong nhiet do trong dam BTCT chiu chay ISO 834 bang Abaqus/CAE 2017:
#  tao mo hinh (10 buoc cua muc 2.4), chay Job, doc ket qua tu file .odb.
#  (Gop hai script cu abaqus_tao_mo_hinh.py va chay_bo_sung.py thanh mot file.)
#
#  Cach chay: dat file nay vao Work Directory, trong Abaqus/CAE chon
#             File > Run Script... (Python 2.7 cua Abaqus).
#  Ket qua : ket_qua_tong_hop.csv va 3 file so lieu dau vao (.txt)
#            trong Work Directory.
#  Don vi  : tonne - mm - s - do C (Bang 2.2 cua do an).
# =============================================================================
# >>> CHI CAN SUA HAI DONG DUOI DAY <<<
CHAY_THU = False          # True: chi chay 1 Job (KB1_BT2_c20_luoi5) de thu
BO_QUA_JOB_DA_CO = True   # True: Job da co file .odb chay xong thi chi doc lai ket qua

from abaqus import *
from abaqusConstants import *
from caeModules import *
import regionToolset
import mesh
from part import EdgeArray
import math
import os
import time

MOC = (1800., 3600., 5400., 7200.)     # 30, 60, 90, 120 phut

# ----------------------------------------------------------------------------
# 1. Tinh chat vat lieu (EN 1992-1-2, EN 1993-1-2), doi sang he tonne-mm-s
# ----------------------------------------------------------------------------
NHIET_DO_LAM = (20., 100., 200., 400., 600., 800., 1000., 1200.)

def bang_dan_nhiet(gioi_han):
    """Tra ve bang ((lambda, T), ...) cho Abaqus. lambda: W/mK = mW/mmK."""
    bang = []
    for T in NHIET_DO_LAM:
        t = T/100.
        if gioi_han == 'tren':
            lam = 2.0 - 0.2451*t + 0.0107*t**2
        else:
            lam = 1.36 - 0.136*t + 0.0057*t**2
        bang.append((round(lam, 2), T))
    return tuple(bang)

def bang_nhiet_dung(do_am):
    """Tra ve bang ((c, T), ...); c: J/kgK x 1e6 = mJ/tonneK."""
    dinh = {0.0: 900., 1.5: 1470., 3.0: 2020.}[do_am]
    if do_am == 0.0:
        diem = ((900., 20.), (900., 100.), (1000., 200.), (1100., 400.), (1100., 1200.))
    else:
        diem = ((900., 20.), (900., 99.9), (dinh, 100.), (dinh, 115.),
                (1000., 200.), (1100., 400.), (1100., 1200.))
    return tuple((c*1.0e6, T) for c, T in diem)

# Phuong an vat lieu: (gioi han he so dan nhiet, do am %). BT2 la mo hinh goc.
PHUONG_AN_BT = {'BT1': ('tren', 1.5), 'BT2': ('duoi', 1.5),
                'BT3': ('tren', 0.0), 'BT4': ('tren', 3.0)}

# Thep theo EN 1993-1-2 (Bang 2.5): ((lambda, T)), ((c, T))
THEP_DAN_NHIET = ((53.33, 20.), (50.67, 100.), (47.34, 200.), (40.68, 400.),
                  (34.02, 600.), (30.69, 700.), (29.69, 730.), (29.52, 735.),
                  (27.3, 800.), (27.3, 900.), (27.3, 1200.))
THEP_NHIET_DUNG = tuple((c*1.0e6, T) for c, T in (
    (440., 20.), (488., 100.), (530., 200.), (606., 400.), (760., 600.),
    (1008., 700.), (2290., 730.), (5000., 735.), (803., 800.), (650., 900.),
    (650., 1200.)))

def du_lieu_iso834():
    """281 diem: moi 10 s den 600 s, moi 30 s den 7200 s."""
    t = list(range(0, 601, 10)) + list(range(630, 7201, 30))
    return tuple((float(ti), 20. + 345.*math.log10(8.*ti/60. + 1.)) for ti in t)

def ghi_file_dau_vao():
    """Ghi 3 file so lieu dung khi nhap bang tay trong giao dien (muc 2.4):
    hai cot, cach nhau bang dau phay. Vat lieu ghi theo mo hinh goc BT2."""
    def ghi(ten_file, bang):
        g = open(ten_file, 'w')
        for x, y in bang:
            g.write('%g, %g\n' % (x, y))
        g.close()
    ghi('iso834_amplitude.txt', du_lieu_iso834())                  # (t s, nhiet do C)
    ghi('betong_he_so_dan_nhiet.txt', bang_dan_nhiet('duoi'))      # (lambda, T)
    ghi('betong_nhiet_dung_rieng.txt', bang_nhiet_dung(1.5))       # (c, T)

# ----------------------------------------------------------------------------
# 2. Ham tao mo hinh (Buoc 1 den Buoc 9 cua muc 2.4)
# ----------------------------------------------------------------------------
def tao_mo_hinh(ten, B=200., H=400., L=3000., c=20., phi=16., kich_ban='KB1',
                vat_lieu='BT2', luoi=5.0, co_thep=False, buoc_lon_nhat=60.):
    """ten: ten Model va Job. kich_ban: 'KB1' (mat day) hoac 'KB2' (day + 2 mat ben).
    co_thep=True: gan vat lieu thep cho hop vuong tuong duong quanh tam thanh.
    buoc_lon_nhat: buoc thoi gian lon nhat cua Abaqus (s)."""
    a = c + phi/2.                      # khoang cach tu tam thanh den mat chiu lua
    s = math.sqrt(math.pi*phi**2/4.)    # canh hop vuong co cung dien tich voi thanh phi
    if ten in mdb.models.keys():
        del mdb.models[ten]
    m = mdb.Model(name=ten)

    # --- Buoc 1: Part, chia vung tai vi tri cot thep va giua nhip ---
    sk = m.ConstrainedSketch(name='__profile__', sheetSize=2.*max(B, H))
    sk.rectangle(point1=(0., 0.), point2=(B, H))
    p = m.Part(name='Part-1', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    p.BaseSolidExtrude(sketch=sk, depth=L)
    del m.sketches['__profile__']
    mat_phang = [(a, YZPLANE), (B - a, YZPLANE), (a, XZPLANE), (H - a, XZPLANE),
                 (L/2., XYPLANE)]
    if co_thep:
        for x in (a - s/2., a + s/2., B - a - s/2., B - a + s/2.):
            mat_phang.append((x, YZPLANE))
        for y in (a - s/2., a + s/2.):
            mat_phang.append((y, XZPLANE))
    for off, pl in mat_phang:
        d = p.DatumPlaneByPrincipalPlane(principalPlane=pl, offset=off)
        p.PartitionCellByDatumPlane(datumPlane=p.datums[d.id], cells=p.cells)

    # --- Buoc 2: Vat lieu va Section ---
    gh, u = PHUONG_AN_BT[vat_lieu]
    bt = m.Material(name='vatlieu betong')
    bt.Density(table=((2.5e-9, ), ))
    bt.Conductivity(temperatureDependency=ON, table=bang_dan_nhiet(gh))
    bt.SpecificHeat(temperatureDependency=ON, table=bang_nhiet_dung(u))
    m.HomogeneousSolidSection(name='betong', material='vatlieu betong', thickness=None)
    p.SectionAssignment(region=regionToolset.Region(cells=p.cells), sectionName='betong')
    if co_thep:
        th = m.Material(name='vatlieu cotthep')
        th.Density(table=((7.85e-9, ), ))
        th.Conductivity(temperatureDependency=ON, table=THEP_DAN_NHIET)
        th.SpecificHeat(temperatureDependency=ON, table=THEP_NHIET_DUNG)
        m.HomogeneousSolidSection(name='cotthep', material='vatlieu cotthep', thickness=None)
        o_thep = None
        for xc in (a, B - a):
            cs = p.cells.getByBoundingBox(xMin=xc - s/2. - 0.01, xMax=xc + s/2. + 0.01,
                                          yMin=a - s/2. - 0.01, yMax=a + s/2. + 0.01,
                                          zMin=-1., zMax=L + 1.)
            o_thep = cs if o_thep is None else o_thep + cs
        p.SectionAssignment(region=regionToolset.Region(cells=o_thep), sectionName='cotthep')

    # --- Buoc 3: Assembly (Instance phu thuoc) ---
    asm = m.rootAssembly
    asm.DatumCsysByDefault(CARTESIAN)
    ins = asm.Instance(name='Part-1-1', part=p, dependent=ON)

    # --- Buoc 4: Set va Surface ---
    e = 0.01
    asm.Set(name='Toan_bo', cells=ins.cells)
    asm.Set(name='Bar_BL', edges=ins.edges.getByBoundingBox(
        xMin=a - e, xMax=a + e, yMin=a - e, yMax=a + e, zMin=-1., zMax=L + 1.))
    asm.Set(name='Bar_BR', edges=ins.edges.getByBoundingBox(
        xMin=B - a - e, xMax=B - a + e, yMin=a - e, yMax=a + e, zMin=-1., zMax=L + 1.))
    mat_day = ins.faces.getByBoundingBox(xMin=-1., xMax=B + 1., yMin=-e, yMax=e,
                                         zMin=-1., zMax=L + 1.)
    if kich_ban == 'KB1':
        ten_mat = 'Fire_bottom'
        asm.Surface(name=ten_mat, side1Faces=mat_day)
    else:
        ten_mat = 'Fire_3mat'
        ben_trai = ins.faces.getByBoundingBox(xMin=-e, xMax=e, yMin=-1., yMax=H + 1.,
                                              zMin=-1., zMax=L + 1.)
        ben_phai = ins.faces.getByBoundingBox(xMin=B - e, xMax=B + e, yMin=-1., yMax=H + 1.,
                                              zMin=-1., zMax=L + 1.)
        asm.Surface(name=ten_mat, side1Faces=mat_day + ben_trai + ben_phai)

    # --- Buoc 5: Step va yeu cau ket qua ---
    m.HeatTransferStep(name='truyen nhiet', previous='Initial', response=TRANSIENT,
                       timePeriod=7200., maxNumInc=10000, initialInc=1., minInc=0.01,
                       maxInc=buoc_lon_nhat, deltmx=20.)
    m.fieldOutputRequests['F-Output-1'].setValues(variables=('NT', ), numIntervals=24,
                                                   timeMarks=ON)
    for ten_set in ('Bar_BL', 'Bar_BR'):
        m.HistoryOutputRequest(name='H-' + ten_set, createStepName='truyen nhiet',
                               variables=('NT', ), region=asm.sets[ten_set], frequency=1)

    # --- Buoc 6: Duong cong ISO 834 va hang so vat ly ---
    m.TabularAmplitude(name='iso834', timeSpan=STEP, smooth=SOLVER_DEFAULT,
                       data=du_lieu_iso834())
    m.setValues(absoluteZero=-273.15, stefanBoltzmann=5.67e-11)

    # --- Buoc 7: Nhiet do ban dau, doi luu va buc xa ---
    m.Temperature(name='T_ban_dau', createStepName='Initial', region=asm.sets['Toan_bo'],
                  distributionType=UNIFORM,
                  crossSectionDistribution=CONSTANT_THROUGH_THICKNESS, magnitudes=(20., ))
    m.FilmCondition(name='Doi_luu', createStepName='truyen nhiet',
                    surface=asm.surfaces[ten_mat], definition=EMBEDDED_COEFF,
                    filmCoeff=0.025, filmCoeffAmplitude='', sinkTemperature=1.0,
                    sinkAmplitude='iso834', sinkDistributionType=UNIFORM, sinkFieldName='')
    m.RadiationToAmbient(name='Buc_xa', createStepName='truyen nhiet',
                         surface=asm.surfaces[ten_mat], radiationType=AMBIENT,
                         distributionType=UNIFORM, field='', emissivity=0.7,
                         ambientTemperature=1.0, ambientTemperatureAmp='iso834')

    # --- Buoc 8: Chia luoi (luoi mn tren mat cat, 500 mm doc dam) ---
    p.setElementType(regions=(p.cells, ),
                     elemTypes=(mesh.ElemType(elemCode=DC3D8, elemLibrary=STANDARD), ))
    p.setMeshControls(regions=p.cells, elemShape=HEX, technique=STRUCTURED)
    p.seedPart(size=luoi, deviationFactor=0.1, minSizeFactor=0.1)
    canh_doc = []
    for ed in p.edges:
        v0, v1 = ed.getVertices()
        P0 = p.vertices[v0].pointOn[0]
        P1 = p.vertices[v1].pointOn[0]
        if abs(P0[0] - P1[0]) < 1e-3 and abs(P0[1] - P1[1]) < 1e-3:
            canh_doc.append(ed)
    so_phan_tu = max(1, int(round(L/2./500.)))
    p.seedEdgeByNumber(edges=EdgeArray(edges=canh_doc), number=so_phan_tu)
    p.generateMesh()
    print('%s: %d canh doc, %d phan tu' % (ten, len(canh_doc), len(p.elements)))

    # --- Buoc 9: Job ---
    j = mdb.Job(name=ten, model=ten, numCpus=2, numDomains=2)
    return j

# ----------------------------------------------------------------------------
# 3. Doc ket qua tu file .odb (Buoc 10)
# ----------------------------------------------------------------------------
def mo_odb(ten):
    """Mo file .odb de doc. Neu file dang mo san trong Abaqus/CAE thi dung luon
    (tra ve dong_lai = False de khong dong file cua nguoi dung)."""
    from odbAccess import openOdb
    duong_dan = os.path.normcase(os.path.abspath(ten + '.odb'))
    for k in session.odbs.keys():
        if os.path.normcase(os.path.abspath(k)) == duong_dan:
            return session.odbs[k], False
    return openOdb(ten + '.odb', readOnly=True), True

def odb_da_xong(ten):
    """True neu da co file .odb va buoc tinh da chay den 7200 s."""
    if not os.path.exists(ten + '.odb'):
        return False
    try:
        odb, dong_lai = mo_odb(ten)
        ok = odb.steps['truyen nhiet'].frames[-1].frameValue > 7199.
        if dong_lai:
            odb.close()
        return ok
    except Exception:
        return False

def doc_ket_qua(ten):
    """Nhiet do tam thanh thep (Set BAR_BL, BAR_BR) tai cac moc MOC."""
    odb, dong_lai = mo_odb(ten)
    step = odb.steps['truyen nhiet']
    kq = {}
    for ten_set in ('BAR_BL', 'BAR_BR'):
        ns = odb.rootAssembly.nodeSets[ten_set]
        gia_tri = []
        for t in MOC:
            fr = min(step.frames, key=lambda f: abs(f.frameValue - t))
            v = fr.fieldOutputs['NT11'].getSubset(region=ns).values
            # Khong dung ham sum(): 'from abaqus import *' da ghi de sum() cua Python
            tong = 0.0
            for x in v:
                tong = tong + x.data
            gia_tri.append(tong/len(v))   # cac nut doc dam co nhiet do bang nhau
        kq[ten_set] = gia_tri
    if dong_lai:
        odb.close()
    return kq

def nut_giua(nodes, y0, z0, xg):
    """Nhan cac nut o do cao y0, mat cat z0, gan x = xg nhat.
    Neu khong co nut dung tai xg, lay hai nut doi xung gan nhat."""
    ung_vien = [n for n in nodes
                if abs(n.coordinates[1] - y0) < 0.01 and abs(n.coordinates[2] - z0) < 0.01]
    if not ung_vien:
        return []
    d0 = 1.0e9
    for n in ung_vien:
        d = abs(n.coordinates[0] - xg)
        if d < d0:
            d0 = d
    return [n.label for n in ung_vien if abs(n.coordinates[0] - xg) <= d0 + 0.01]

def doc_diem_giua(ten, B, H, L, c, phi=16.):
    """Nhiet do giua day dam (x = B/2, y = a) va giua mat tren (x = B/2, y = H)
    tai mat cat giua nhip; dung cho cac Job chay ba mat."""
    a = c + phi/2.
    odb, dong_lai = mo_odb(ten)
    ins = odb.rootAssembly.instances['PART-1-1']
    step = odb.steps['truyen nhiet']
    diem = {'giua_day': nut_giua(ins.nodes, a, L/2., B/2.),
            'giua_mat_tren': nut_giua(ins.nodes, H, L/2., B/2.)}
    kq = {}
    for ten_diem, nhan in diem.items():
        if not nhan:
            print('Khong tim thay nut cho ' + ten_diem + ' trong ' + ten)
            continue
        gia_tri = []
        for t in MOC:
            fr = min(step.frames, key=lambda fm: abs(fm.frameValue - t))
            tong = 0.0
            dem = 0
            for v in fr.fieldOutputs['NT11'].values:
                if v.instance.name == 'PART-1-1' and v.nodeLabel in nhan:
                    tong = tong + v.data
                    dem = dem + 1
            gia_tri.append(tong/dem)
        kq[ten_diem] = gia_tri
    if dong_lai:
        odb.close()
    return kq

def chay(ten, doc_giua=False, **kw):
    """Tao mo hinh, chay Job (neu can) va doc ket qua. Tra ve dict diem -> 4 gia tri."""
    if BO_QUA_JOB_DA_CO and odb_da_xong(ten):
        print('%s: da co file .odb chay xong - chi doc ket qua' % ten)
    else:
        j = tao_mo_hinh(ten, **kw)
        j.submit(consistencyChecking=OFF)
        j.waitForCompletion()
    kq = doc_ket_qua(ten)
    if doc_giua:
        kq.update(doc_diem_giua(ten, kw.get('B', 200.), kw.get('H', 400.),
                                kw.get('L', 3000.), kw.get('c', 20.), kw.get('phi', 16.)))
    return kq
# ----------------------------------------------------------------------------
# 4. Danh sach cac truong hop cua Chuong 3 (52 Job)
# ----------------------------------------------------------------------------
def danh_sach():
    """52 Job dung cho Chuong 3 va muc 2.7 (xem Bang A.1 cua do an)."""
    ds = []
    lop_bv = (20., 50., 70.)
    # (a) Hoi tu luoi: KB1, BT2, c = 20 mm, luoi 10 / 5 / 2,5 mm (luoi 5 mm la mo hinh goc) - Bang 3.3
    for lw in (10., 5., 2.5):
        ds.append(('KB1_BT2_c20_luoi%s' % ('%g' % lw).replace('.', '_'),
                   dict(c=20., vat_lieu='BT2', luoi=lw)))
    # (b) Buoc thoi gian lon nhat 2 s (KB1, BT2, c = 20 mm) - Bang 3.3
    ds.append(('KB1_BT2_c20_dt2', dict(c=20., vat_lieu='BT2', buoc_lon_nhat=2.)))
    # (c) Mo hinh goc BT2, phi16, c = 50 va 70 mm - Bang 3.1, 3.6, 3.7, 3.12, 3.14
    for c in (50., 70.):
        ds.append(('KB1_BT2_c%d' % c, dict(c=c, vat_lieu='BT2')))
    # (d) Gioi han tren BT1 va do am 0 %, 3 % (BT3, BT4), chay mat day - Bang 3.1, 3.6, 3.7, 3.12, 3.13
    for vl in ('BT1', 'BT3', 'BT4'):
        for c in lop_bv:
            ds.append(('KB1_%s_c%d' % (vl, c), dict(c=c, vat_lieu=vl)))
    # (e) Kich thuoc dam: cho mat day (BT1, kiem tra cot KB1 cua Bang 3.9) va
    #     chay ba mat (BT2, Bang 3.9, 3.10); KB2 doc them diem giua day va giua mat tren
    kich_thuoc = (('goc', 200., 400., 3000.), ('PA1', 200., 300., 3000.),
                  ('PA2', 300., 300., 2000.), ('PA3', 300., 500., 1000.))
    for pa, B, H, L in kich_thuoc[1:]:
        for c in lop_bv:
            ds.append(('KB1_BT1_%s_c%d' % (pa, c),
                       dict(B=B, H=H, L=L, c=c, kich_ban='KB1', vat_lieu='BT1')))
    for pa, B, H, L in kich_thuoc:
        for c in lop_bv:
            ds.append(('KB2_BT2_%s_c%d' % (pa, c),
                       dict(B=B, H=H, L=L, c=c, kich_ban='KB2', vat_lieu='BT2',
                            doc_giua=True)))
    # (f) Duong kinh phi12, phi14 voi BT2 va BT1 - Bang 3.14
    for vl in ('BT2', 'BT1'):
        for phi in (12., 14.):
            for c in lop_bv:
                ds.append(('KB1_%s_phi%d_c%d' % (vl, phi, c), dict(c=c, phi=phi, vat_lieu=vl)))
    # (g) Mo hinh co vung thep (hop vuong tuong duong phi16 cho 2 thanh duoi), muc 2.7 - Bang 2.16
    for c in lop_bv:
        ds.append(('KB1_BT2_cothep_c%d' % c, dict(c=c, vat_lieu='BT2', co_thep=True)))
    ds.append(('KB2_BT2_cothep_c20',
               dict(c=20., kich_ban='KB2', vat_lieu='BT2', co_thep=True)))
    return ds


# ----------------------------------------------------------------------------
# 5. Chuong trinh chinh
# ----------------------------------------------------------------------------
if __name__ == '__main__':
    ghi_file_dau_vao()
    ds = danh_sach()
    if CHAY_THU:
        ds = [x for x in ds if x[0] == 'KB1_BT2_c20_luoi5']
    f = open('ket_qua_tong_hop.csv', 'w')
    f.write('job,diem,T30,T60,T90,T120\n')
    bat_dau = time.time()
    loi = []
    for k, (ten, kw) in enumerate(ds):
        print('[%d/%d] %s' % (k + 1, len(ds), ten))
        try:
            kq = chay(ten, **kw)
        except Exception as err:
            print('LOI o Job %s: %s' % (ten, err))
            loi.append(ten)
            continue
        for diem in sorted(kq.keys()):
            f.write('%s,%s,%s\n' % (ten, diem, ','.join('%.1f' % x for x in kq[diem])))
        f.flush()
    f.close()
    print('Xong %d Job trong %.0f phut. Ket qua: ket_qua_tong_hop.csv'
          % (len(ds) - len(loi), (time.time() - bat_dau)/60.))
    if loi:
        print('Cac Job bi loi (chay lai rieng): ' + ', '.join(loi))
