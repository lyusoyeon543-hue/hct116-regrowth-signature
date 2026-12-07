"""Nakano et al., Cell Death Discov 2025;11:282  Table S2 (MOESM4) 에서 생성.
클러스터별 DEG 상위 100개를 기능군으로 분해한 유전자 세트.
non-cycling = C0, C2, C3 / cycling = C1, C4, C5  (논문 분류)

C3 = 번역 고발현 비증식 상태. 재증식 2일차 분석의 C4day2(RPL17, EEF1G) 대응체.
     단 p53 표적 유전자와 뒤섞여 있어 C3_translation / C3_p53 으로 분리해 둠.
C2, C5 = 인터페론 자극 유전자가 지배적. 논문 본문에서 논의되지 않은 축.
"""

GENESETS = {
    "C3_full": [
        "ABHD2", "ANKRA2", "AQP3", "ATOX1", "ATP5I", "BBC3", "BTG1", "C19orf33", "C4orf48",
        "C9orf16", "CD81", "CDKN1A", "CES2", "COL17A1", "CPEB4", "DSP", "EEF1A1", "EEF1G",
        "EPPK1", "FAM107B", "FDXR", "FLNA", "FOSL2", "FXYD3", "GALNT1", "GAMT", "GCC2",
        "GNAS", "GPX1", "GPX2", "GRN", "IFI27", "IFI6", "JUND", "KRT19", "LAMB3", "MDM2",
        "MT-ATP8", "MT-ND4L", "NDUFB1", "NDUFV3", "NEAT1", "NENF", "OPTN", "PDLIM1",
        "PLCD3", "PNRC1", "POLD4", "PROCR", "PRODH", "PSAP", "PSTPIP2", "PVRL4", "RETSAT",
        "RHOC", "ROMO1", "RPL17", "RPL22", "RPL26", "RPL39", "RPL41", "RPS17", "RPS17L",
        "RRM2B", "S100A10", "S100A11", "S100P", "SAT1", "SAV1", "SERPINB5", "SERPINE2",
        "SFN", "SMIM22", "SUGCT", "SYF2", "SYTL1", "TAX1BP3", "TCEA3", "TMEM256", "TP53I3",
        "TP53INP1", "TP53TG1", "TXNIP", "UQCR11-1", "USP53", "WBSCR27", "WDR24", "XPC",
        "YPEL3", "ZMAT3", "ZNF524"
    ],
    "C3_translation": [
        "EEF1A1", "EEF1G", "RPL17", "RPL22", "RPL26", "RPL39", "RPL41", "RPS17", "RPS17L"
    ],
    "C3_p53": [
        "BBC3", "CDKN1A", "FDXR", "MDM2", "RRM2B", "TP53I3", "TP53INP1", "TP53TG1",
        "TXNIP", "XPC", "ZMAT3"
    ],
    "C0_secretory": [
        "ALDH3A1", "ARPC1B", "BMP4", "C9orf16", "CCND2", "CDH17", "CHPF", "EPB41L2",
        "FAM3D", "FAT1", "FTH1", "GOLM1", "GPRC5A", "HEPH", "HMGCS2", "HSPG2", "IGFBP2",
        "IGFL2", "MT-ND3", "MT-ND4L", "MUC6", "MXD4", "NEAT1", "PARM1", "PIGR", "PON2",
        "PRSS3", "RPL22", "RPL39", "RPL41", "RRBP1", "SELENBP1", "SELM", "SOD3", "ST6GAL1",
        "TSPAN1", "TSPAN3", "TSPAN8"
    ],
    "C2_interferon": [
        "BST2", "C19orf66", "DTX3L", "EPSTI1", "IFI27", "IFI44", "IFI44L", "IFI6", "IFIT1",
        "IFIT3", "IFITM3", "ISG15", "ISG20", "LGALS3BP", "LGALS9", "MX1", "OAS3", "PARP9",
        "RSAD2", "SAMD9", "TNFSF10"
    ],
    "C2_p53": [
        "BBC3", "CDKN1A", "FDXR", "GDF15", "MDM2", "PLK3", "RRM2B", "TP53I3", "TXNIP",
        "XPC", "ZMAT3"
    ],
    "C4_mitotic": [
        "AURKA", "BIRC5", "CCNB1", "CDC20", "CDK1", "CDKN3", "CENPE", "CENPF", "CKAP2",
        "CKS1B", "CKS2", "CLSPN", "HMGB2", "KPNA2", "MKI67", "NUSAP1", "PBK", "PLK1",
        "PRC1", "RRM2", "STMN1", "TOP2A", "TPX2", "UBE2C", "UBE2S"
    ],
    "C5_ifn_cycling": [
        "BST2", "DDX58", "EPSTI1", "IFI27", "IFI35", "IFI44", "IFI44L", "IFI6", "IFIT1",
        "IFIT3", "IFITM3", "IRF7", "ISG15", "MX1", "PARP9", "PSMB9", "SAMHD1"
    ],
    "wnt_myc_axis": [
        "ASCL2", "AXIN2", "CCND2", "CDK6", "CDX1", "CLDN3", "CLDN4", "LGR5", "MYC",
        "NOTUM", "RNF43", "SMOC2", "SOX4", "SP5", "TCF7L2"
    ],
}
