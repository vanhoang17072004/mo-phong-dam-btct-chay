# -*- coding: utf-8 -*-
"""
Loi giai sai phan huu han 2D (the tich huu han, nut dat tai bien, so do hien)
cho bai toan truyen nhiet tren mat cat dam BTCT chiu chay ISO 834.
Dung de kiem tra so hoc mo hinh Abaqus (Phu luc B cua do an).
Don vi SI: m, s, W, J, kg; nhiet do theo do C.
"""
import numpy as np
 
SIGMA = 5.67e-8          # hang so Stefan-Boltzmann (W/m2K4)
T_ABS = 273.15           # do khong tuyet doi (K)
H_CONV = 25.0            # he so doi luu mat chiu lua (W/m2K)
EMIS = 0.7               # do phat xa hieu dung (eps_m * eps_f)
RHO = 2500.0             # khoi luong rieng be tong (kg/m3)
 
# ---------- Duong cong ISO 834: 281 diem nhu file iso834_amplitude.txt ----------
T_TAB = np.concatenate([np.arange(0, 601, 10), np.arange(630, 7201, 30)]).astype(float)
THETA_TAB = 20.0 + 345.0*np.log10(8.0*T_TAB/60.0 + 1.0)
 
def iso834(t):
    """Nhiet do khi chay (do C) tai thoi diem t (s), noi suy tuyen tinh nhu Abaqus."""
    return np.interp(t, T_TAB, THETA_TAB)
 
# ---------- Tinh chat nhiet cua be tong (EN 1992-1-2), dang bang nhu Abaqus ----------
T_LAM = np.array([20, 100, 200, 400, 600, 800, 1000, 1200.])
 
def bang_he_so_dan_nhiet(gioi_han):
    th = T_LAM/100.0
    if gioi_han == 'tren':
        lam = 2.0 - 0.2451*th + 0.0107*th**2
    else:
        lam = 1.36 - 0.136*th + 0.0057*th**2
    return T_LAM, np.round(lam, 2)
 
def bang_nhiet_dung_rieng(do_am):
    """Nhiet dung rieng (J/kgK); dinh 900/1470/2020 o 100-115 do C voi u = 0/1,5/3 %."""
    dinh = {0.0: 900.0, 1.5: 1470.0, 3.0: 2020.0}[do_am]
    if do_am == 0.0:
        return np.array([20, 100, 200, 400, 1200.]), np.array([900, 900, 1000, 1100, 1100.])
    return (np.array([20, 99.9, 100, 115, 200, 400, 1200.]),
            np.array([900, 900, dinh, dinh, 1000, 1100, 1100.]))
 
PHUONG_AN = {'BT1': ('tren', 1.5), 'BT2': ('duoi', 1.5),
             'BT3': ('tren', 0.0), 'BT4': ('tren', 3.0),
             'BT2_u3': ('duoi', 3.0)}
 
def khoi_luong_rieng(T, rho20):
    """Khoi luong rieng (kg/m3) giam theo nhiet do do nuoc bay hoi,
    EN 1992-1-2 dieu 3.3.2: he so 1 (den 115 C), 0,98 (200 C), 0,95 (400 C), 0,88 (1200 C)."""
    return rho20*np.interp(T, [20., 115., 200., 400., 1200.], [1.0, 1.0, 0.98, 0.95, 0.88])


def giai(B=0.200, H=0.400, kich_ban='KB1', vat_lieu='BT2', dx=0.002, dt=0.5,
         t_cuoi=7200.0, diem_doc=None, moc_thoi_gian=(1800, 3600, 5400, 7200),
         h_mat_tren=0.0, luu_truong=(), luu_moi=None, rho20=RHO, rho_thay_doi=False):
    """Giai bai toan tren mat cat B x H (m).
    kich_ban: 'KB1' - chay mat day; 'KB2' - chay mat day va hai mat ben.
    diem_doc: dict ten -> (x, y) (m), goc toa do o goc duoi trai.
    h_mat_tren: he so trao doi nhiet o mat tren (0 = doan nhiet).
    rho20, rho_thay_doi: khoi luong rieng o 20 C (kg/m3); neu rho_thay_doi = True
        thi khoi luong rieng giam theo nhiet do (EN 1992-1-2, dieu 3.3.2).
    luu_moi: neu khac None, luu nhiet do cac diem doc sau moi luu_moi giay.
    Tra ve: dict ten -> list nhiet do tai moc_thoi_gian (va lich su, truong neu yeu cau)."""
    gh, u = PHUONG_AN[vat_lieu]
    Tl, lam_tab = bang_he_so_dan_nhiet(gh)
    Tc, c_tab = bang_nhiet_dung_rieng(u)
    nx, ny = int(round(B/dx)) + 1, int(round(H/dx)) + 1
    # the tich dieu khien (tren 1 m dai): nut bien chi co nua o, nut goc 1/4 o
    wx = np.full(nx, dx); wx[[0, -1]] = dx/2
    wy = np.full(ny, dx); wy[[0, -1]] = dx/2
    V = np.outer(wx, wy)
    T = np.full((nx, ny), 20.0)
    diem_doc = diem_doc or {}
    chi_so = {k: (int(round(x/dx)), int(round(y/dx))) for k, (x, y) in diem_doc.items()}
    # diem doc phai nam dung tren nut luoi (tranh lam tron ve nut lan can)
    for x, y in diem_doc.values():
        assert abs(x/dx - round(x/dx)) < 1e-9 and abs(y/dx - round(y/dx)) < 1e-9
    ket_qua = {k: [] for k in diem_doc}
    lich_su = {k: [] for k in diem_doc}; t_ls = []
    truong = {}
    moc = list(moc_thoi_gian)
    n_buoc = int(round(t_cuoi/dt))
 
    def dong_nhiet_lua(Ts, Tg):
        """Dong nhiet tu dam chay vao be mat (W/m2): doi luu + buc xa."""
        return H_CONV*(Tg - Ts) + EMIS*SIGMA*((Tg + T_ABS)**4 - (Ts + T_ABS)**4)
 
    for n in range(n_buoc):
        t = n*dt
        Tg = iso834(t)
        lam = np.interp(T, Tl, lam_tab)
        # he so dan nhiet tai mat giua hai nut: trung binh cong
        lx = 0.5*(lam[1:, :] + lam[:-1, :])
        ly = 0.5*(lam[:, 1:] + lam[:, :-1])
        qx = lx*(T[1:, :] - T[:-1, :])/dx*wy[None, :]
        qy = ly*(T[:, 1:] - T[:, :-1])/dx*wx[:, None]
        Q = np.zeros_like(T)
        Q[:-1, :] += qx; Q[1:, :] -= qx
        Q[:, :-1] += qy; Q[:, 1:] -= qy
        Q[:, 0] += dong_nhiet_lua(T[:, 0], Tg)*wx           # mat day y = 0
        if kich_ban == 'KB2':
            Q[0, :] += dong_nhiet_lua(T[0, :], Tg)*wy       # mat ben x = 0
            Q[-1, :] += dong_nhiet_lua(T[-1, :], Tg)*wy     # mat ben x = B
        if h_mat_tren > 0:
            Q[:, -1] += h_mat_tren*(20.0 - T[:, -1])*wx
        c = np.interp(T, Tc, c_tab)
        rho = khoi_luong_rieng(T, rho20) if rho_thay_doi else rho20
        T = T + dt*Q/(rho*c*V)
        t = (n + 1)*dt
        if moc and abs(t - moc[0]) < dt/2:
            for k, (i, j) in chi_so.items():
                ket_qua[k].append(float(T[i, j]))
            moc.pop(0)
        if luu_moi and abs(t/luu_moi - round(t/luu_moi)) < 1e-9:
            t_ls.append(t)
            for k, (i, j) in chi_so.items():
                lich_su[k].append(float(T[i, j]))
        for tt in luu_truong:
            if abs(t - tt) < dt/2:
                truong[tt] = T.copy()
    out = {'ket_qua': ket_qua}
    if luu_moi:
        out['t'] = np.array(t_ls); out['lich_su'] = {k: np.array(v) for k, v in lich_su.items()}
    if luu_truong:
        out['truong'] = truong; out['x'] = np.arange(nx)*dx; out['y'] = np.arange(ny)*dx
    return out
 
if __name__ == '__main__':
    # Vi du: dam 200 x 400 mm, chay mat day (KB1), BT2, c = 20 mm, phi 16 -> a = 28 mm
    a = 0.028
    kq = giai(kich_ban='KB1', vat_lieu='BT2', diem_doc={'Bar_BL': (a, a)})
    for t, T in zip((30, 60, 90, 120), kq['ket_qua']['Bar_BL']):
        print('t = %3d phut: T_thep = %.1f do C' % (t, T))
