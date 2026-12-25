!> Zero-dependency PNG screenshot writer in 100% standard Fortran 2018.
!>
!> Encodes spec-compliant 8-bit RGB truecolor PNG files using hand-written
!> IEEE 802.3 CRC-32, RFC 1950 Adler-32, adaptive PNG Sub/Up/Paeth scanline
!> filtering, and RFC 1951 fixed-Huffman LZ77 deflate compression (with
!> stored-block fallback) written via Fortran 2008 unformatted stream I/O.
!> No zlib, no libpng, no C interop.
module swirltran_png
  use, intrinsic :: iso_fortran_env, only: int8
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       NUM_THEMES, LUT_SIZE, DISPLAY_OLED, DISPLAY_CRT, NUM_DISPLAY_PROFILES, &
       display_apply_optics, ign_dither, palette_sample_linear
  implicit none
  private

  public :: MAX_PNG_DIM, apng_writer_t
  public :: crc32_bytes, adler32_bytes
  public :: encode_rgb_png_bytes
  public :: write_rgb_png, write_field_png, write_palette_sheet_png, write_studio_tui_png
  public :: write_cinema_png, write_bench_card_png, write_quad_showcase_png, &
            write_quad_rgb_showcase_png, write_earth_showcase_png, png_overlay_vibe_plaque
  public :: is_safe_png_path
  public :: apng_begin, apng_add_field_frame, apng_add_rgb_frame, apng_finish, verify_png_file
  public :: blend_pixel, draw_sdf_rrect, draw_rrect_shadow, draw_glow_dot, draw_sdf_line
  public :: draw_sdf_text, measure_sdf_text

  integer, parameter :: MAX_PNG_DIM = 4096
  integer(i64), parameter :: M32 = 4294967295_i64       ! 0xffffffff
  integer(i64), parameter :: ADLER_MOD = 65521_i64
  integer, parameter :: MAX_STORED_BLOCK = 65535
  integer(i64), parameter :: CRC_TAB(0:255) = [ &
               0_i64, 1996959894_i64, 3993919788_i64, 2567524794_i64, &
       124634137_i64, 1886057615_i64, 3915621685_i64, 2657392035_i64, &
       249268274_i64, 2044508324_i64, 3772115230_i64, 2547177864_i64, &
       162941995_i64, 2125561021_i64, 3887607047_i64, 2428444049_i64, &
       498536548_i64, 1789927666_i64, 4089016648_i64, 2227061214_i64, &
       450548861_i64, 1843258603_i64, 4107580753_i64, 2211677639_i64, &
       325883990_i64, 1684777152_i64, 4251122042_i64, 2321926636_i64, &
       335633487_i64, 1661365465_i64, 4195302755_i64, 2366115317_i64, &
       997073096_i64, 1281953886_i64, 3579855332_i64, 2724688242_i64, &
      1006888145_i64, 1258607687_i64, 3524101629_i64, 2768942443_i64, &
       901097722_i64, 1119000684_i64, 3686517206_i64, 2898065728_i64, &
       853044451_i64, 1172266101_i64, 3705015759_i64, 2882616665_i64, &
       651767980_i64, 1373503546_i64, 3369554304_i64, 3218104598_i64, &
       565507253_i64, 1454621731_i64, 3485111705_i64, 3099436303_i64, &
       671266974_i64, 1594198024_i64, 3322730930_i64, 2970347812_i64, &
       795835527_i64, 1483230225_i64, 3244367275_i64, 3060149565_i64, &
      1994146192_i64,   31158534_i64, 2563907772_i64, 4023717930_i64, &
      1907459465_i64,  112637215_i64, 2680153253_i64, 3904427059_i64, &
      2013776290_i64,  251722036_i64, 2517215374_i64, 3775830040_i64, &
      2137656763_i64,  141376813_i64, 2439277719_i64, 3865271297_i64, &
      1802195444_i64,  476864866_i64, 2238001368_i64, 4066508878_i64, &
      1812370925_i64,  453092731_i64, 2181625025_i64, 4111451223_i64, &
      1706088902_i64,  314042704_i64, 2344532202_i64, 4240017532_i64, &
      1658658271_i64,  366619977_i64, 2362670323_i64, 4224994405_i64, &
      1303535960_i64,  984961486_i64, 2747007092_i64, 3569037538_i64, &
      1256170817_i64, 1037604311_i64, 2765210733_i64, 3554079995_i64, &
      1131014506_i64,  879679996_i64, 2909243462_i64, 3663771856_i64, &
      1141124467_i64,  855842277_i64, 2852801631_i64, 3708648649_i64, &
      1342533948_i64,  654459306_i64, 3188396048_i64, 3373015174_i64, &
      1466479909_i64,  544179635_i64, 3110523913_i64, 3462522015_i64, &
      1591671054_i64,  702138776_i64, 2966460450_i64, 3352799412_i64, &
      1504918807_i64,  783551873_i64, 3082640443_i64, 3233442989_i64, &
      3988292384_i64, 2596254646_i64,   62317068_i64, 1957810842_i64, &
      3939845945_i64, 2647816111_i64,   81470997_i64, 1943803523_i64, &
      3814918930_i64, 2489596804_i64,  225274430_i64, 2053790376_i64, &
      3826175755_i64, 2466906013_i64,  167816743_i64, 2097651377_i64, &
      4027552580_i64, 2265490386_i64,  503444072_i64, 1762050814_i64, &
      4150417245_i64, 2154129355_i64,  426522225_i64, 1852507879_i64, &
      4275313526_i64, 2312317920_i64,  282753626_i64, 1742555852_i64, &
      4189708143_i64, 2394877945_i64,  397917763_i64, 1622183637_i64, &
      3604390888_i64, 2714866558_i64,  953729732_i64, 1340076626_i64, &
      3518719985_i64, 2797360999_i64, 1068828381_i64, 1219638859_i64, &
      3624741850_i64, 2936675148_i64,  906185462_i64, 1090812512_i64, &
      3747672003_i64, 2825379669_i64,  829329135_i64, 1181335161_i64, &
      3412177804_i64, 3160834842_i64,  628085408_i64, 1382605366_i64, &
      3423369109_i64, 3138078467_i64,  570562233_i64, 1426400815_i64, &
      3317316542_i64, 2998733608_i64,  733239954_i64, 1555261956_i64, &
      3268935591_i64, 3050360625_i64,  752459403_i64, 1541320221_i64, &
      2607071920_i64, 3965973030_i64, 1969922972_i64,   40735498_i64, &
      2617837225_i64, 3943577151_i64, 1913087877_i64,   83908371_i64, &
      2512341634_i64, 3803740692_i64, 2075208622_i64,  213261112_i64, &
      2463272603_i64, 3855990285_i64, 2094854071_i64,  198958881_i64, &
      2262029012_i64, 4057260610_i64, 1759359992_i64,  534414190_i64, &
      2176718541_i64, 4139329115_i64, 1873836001_i64,  414664567_i64, &
      2282248934_i64, 4279200368_i64, 1711684554_i64,  285281116_i64, &
      2405801727_i64, 4167216745_i64, 1634467795_i64,  376229701_i64, &
      2685067896_i64, 3608007406_i64, 1308918612_i64,  956543938_i64, &
      2808555105_i64, 3495958263_i64, 1231636301_i64, 1047427035_i64, &
      2932959818_i64, 3654703836_i64, 1088359270_i64,  936918000_i64, &
      2847714899_i64, 3736837829_i64, 1202900863_i64,  817233897_i64, &
      3183342108_i64, 3401237130_i64, 1404277552_i64,  615818150_i64, &
      3134207493_i64, 3453421203_i64, 1423857449_i64,  601450431_i64, &
      3009837614_i64, 3294710456_i64, 1567103746_i64,  711928724_i64, &
      3020668471_i64, 3272380065_i64, 1510334235_i64,  755167117_i64 ]

  integer, parameter :: FX_LIT_BITS(0:285) = [ &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8,   8, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9,   9, &
      7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7,   7, &
      7,   7,   7,   7,   7,   7,   7,   7,   8,   8,   8,   8,   8,   8 ]
  integer, parameter :: FX_LIT_CODE(0:285) = [ &
     12, 140,  76, 204,  44, 172, 108, 236,  28, 156,  92, 220,  60, 188, 124, 252, &
      2, 130,  66, 194,  34, 162,  98, 226,  18, 146,  82, 210,  50, 178, 114, 242, &
     10, 138,  74, 202,  42, 170, 106, 234,  26, 154,  90, 218,  58, 186, 122, 250, &
      6, 134,  70, 198,  38, 166, 102, 230,  22, 150,  86, 214,  54, 182, 118, 246, &
     14, 142,  78, 206,  46, 174, 110, 238,  30, 158,  94, 222,  62, 190, 126, 254, &
      1, 129,  65, 193,  33, 161,  97, 225,  17, 145,  81, 209,  49, 177, 113, 241, &
      9, 137,  73, 201,  41, 169, 105, 233,  25, 153,  89, 217,  57, 185, 121, 249, &
      5, 133,  69, 197,  37, 165, 101, 229,  21, 149,  85, 213,  53, 181, 117, 245, &
     13, 141,  77, 205,  45, 173, 109, 237,  29, 157,  93, 221,  61, 189, 125, 253, &
     19, 275, 147, 403,  83, 339, 211, 467,  51, 307, 179, 435, 115, 371, 243, 499, &
     11, 267, 139, 395,  75, 331, 203, 459,  43, 299, 171, 427, 107, 363, 235, 491, &
     27, 283, 155, 411,  91, 347, 219, 475,  59, 315, 187, 443, 123, 379, 251, 507, &
      7, 263, 135, 391,  71, 327, 199, 455,  39, 295, 167, 423, 103, 359, 231, 487, &
     23, 279, 151, 407,  87, 343, 215, 471,  55, 311, 183, 439, 119, 375, 247, 503, &
     15, 271, 143, 399,  79, 335, 207, 463,  47, 303, 175, 431, 111, 367, 239, 495, &
     31, 287, 159, 415,  95, 351, 223, 479,  63, 319, 191, 447, 127, 383, 255, 511, &
      0,  64,  32,  96,  16,  80,  48, 112,   8,  72,  40, 104,  24,  88,  56, 120, &
      4,  68,  36, 100,  20,  84,  52, 116,   3, 131,  67, 195,  35, 163 ]
  integer, parameter :: FX_DIST_CODE(0:29) = [ &
      0,  16,   8,  24,   4,  20,  12,  28,   2,  18,  10,  26,   6,  22,  14,  30, &
      1,  17,   9,  25,   5,  21,  13,  29,   3,  19,  11,  27,   7,  23 ]
  integer, parameter :: FX_LEN_SYM(3:258) = [ &
    257, 258, 259, 260, 261, 262, 263, 264, 265, 265, 266, 266, 267, 267, 268, 268, &
    269, 269, 269, 269, 270, 270, 270, 270, 271, 271, 271, 271, 272, 272, 272, 272, &
    273, 273, 273, 273, 273, 273, 273, 273, 274, 274, 274, 274, 274, 274, 274, 274, &
    275, 275, 275, 275, 275, 275, 275, 275, 276, 276, 276, 276, 276, 276, 276, 276, &
    277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, 277, &
    278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, 278, &
    279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, 279, &
    280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, &
    281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, &
    281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, 281, &
    282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, &
    282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, 282, &
    283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, &
    283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, 283, &
    284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, &
    284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 284, 285 ]
  integer, parameter :: FX_LEN_EB(3:258) = [ &
      0,   0,   0,   0,   0,   0,   0,   0,   1,   1,   1,   1,   1,   1,   1,   1, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5, &
      5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   5,   0 ]
  integer, parameter :: FX_LEN_EV(3:258) = [ &
      0,   0,   0,   0,   0,   0,   0,   0,   0,   1,   0,   1,   0,   1,   0,   1, &
      0,   1,   2,   3,   0,   1,   2,   3,   0,   1,   2,   3,   0,   1,   2,   3, &
      0,   1,   2,   3,   4,   5,   6,   7,   0,   1,   2,   3,   4,   5,   6,   7, &
      0,   1,   2,   3,   4,   5,   6,   7,   0,   1,   2,   3,   4,   5,   6,   7, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
     16,  17,  18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
     16,  17,  18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
     16,  17,  18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31, &
      0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15, &
     16,  17,  18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,   0 ]

  type :: apng_writer_t
    logical :: active = .false.
    integer :: unit_no = -1
    integer :: nx = 0
    integer :: ny = 0
    integer :: scale = 2
    integer :: img_w = 0
    integer :: img_h = 0
    integer :: fps = 20
    integer :: frame_count = 0
    integer :: seq_num = 0
    integer :: cached_theme_id = -1
    type(palette_lut_t) :: cached_lut
    integer(i64) :: actl_pos = 0_i64
    character(len=256) :: path = ''
  end type apng_writer_t

contains

  !> Streaming IEEE 802.3 CRC-32 update via 256-entry table (~10x faster than bit loop).
  pure function crc32_update(crc_in, bytes, n) result(crc)
    integer(i64), intent(in) :: crc_in
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer(i64) :: crc
    integer :: i, idx

    crc = crc_in
    do i = 1, n
      idx = int(iand(ieor(crc, int(iachar(bytes(i)), i64)), 255_i64))
      crc = ieor(shiftr(crc, 8), CRC_TAB(idx))
    end do
  end function crc32_update

  !> Compute IEEE 802.3 CRC-32 over raw byte buffer using 256-entry lookup table.
  pure function crc32_bytes(bytes, n) result(crc)
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer(i64) :: crc
    crc = ieor(crc32_update(M32, bytes, n), M32)
  end function crc32_bytes

  !> Compute RFC 1950 Adler-32 checksum with 5552-byte deferred modulo (~15x faster).
  pure function adler32_bytes(bytes, n) result(adler)
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer(i64) :: adler, s1, s2
    integer :: i, i_end

    s1 = 1_i64
    s2 = 0_i64
    i = 1
    do while (i <= n)
      i_end = min(n, i + 5551)
      do while (i <= i_end)
        s1 = s1 + int(iachar(bytes(i)), i64)
        s2 = s2 + s1
        i = i + 1
      end do
      s1 = mod(s1, ADLER_MOD)
      s2 = mod(s2, ADLER_MOD)
    end do
    adler = ior(shiftl(s2, 16), s1)
  end function adler32_bytes

  !> Reject empty, overly long, control-char, backslash, or ".." PNG paths.
  !> A single Windows drive prefix "X:/" is allowed. Any other colon is not.
  pure function is_safe_png_path(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, i, ic

    n = len_trim(path)
    ok = (n > 0 .and. n <= 240 .and. index(path(1:n), '..') == 0 .and. &
          index(path(1:n), '\') == 0 .and. colon_is_drive_or_absent(path(1:n)) .and. &
          index(path(1:n), '//') == 0)
    if (.not. ok) return
    do i = 1, n
      ic = iachar(path(i:i))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
        ok = .false.
        return
      end if
    end do
  end function is_safe_png_path

  !> A colon is allowed only as a Windows drive prefix "X:/".
  !> Drive-relative "X:name", URLs, and NTFS stream names stay rejected.
  pure function colon_is_drive_or_absent(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, ic, colon_at

    n = len(path)
    colon_at = index(path, ':')
    if (colon_at == 0) then
      ok = .true.
      return
    end if
    ok = .false.
    if (n < 3 .or. colon_at /= 2) return
    if (path(3:3) /= '/') return
    if (index(path(3:), ':') > 0) return
    ic = iachar(path(1:1))
    ok = (ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
         (ic >= iachar('a') .and. ic <= iachar('z'))
  end function colon_is_drive_or_absent

  !> Encode a complete 8-bit RGB truecolor PNG into an in-memory byte array.
  subroutine encode_rgb_png_bytes(rgb, width, height, png_bytes, png_len, st)
    integer, intent(in) :: width, height
    integer, intent(in) :: rgb(3, width, height)
    character(len=1), allocatable, intent(out) :: png_bytes(:)
    integer, intent(out) :: png_len
    type(status_t), intent(out) :: st
    integer :: z_len, pos
    character(len=1), allocatable :: zbuf(:)
    character(len=1) :: ihdr(13), empty_buf(1)

    st = status_ok()
    png_len = 0
    if (width < 1 .or. height < 1 .or. width > MAX_PNG_DIM .or. height > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'encode_rgb_png_bytes: dimensions out of 1..4096')
      return
    end if
    call encode_rgb_zlib(rgb, width, height, zbuf, z_len)
    ! 8 (sig) + 25 (IHDR) + (12 + z_len) (IDAT) + 12 (IEND)
    png_len = 8 + 25 + 12 + z_len + 12
    allocate(png_bytes(png_len))
    png_bytes(1:8) = [achar(137), achar(80), achar(78), achar(71), &
                      achar(13), achar(10), achar(26), achar(10)]
    pos = 8
    call put_be32(ihdr(1:4), int(width, i64))
    call put_be32(ihdr(5:8), int(height, i64))
    ihdr(9)  = achar(8)
    ihdr(10) = achar(2)
    ihdr(11) = achar(0)
    ihdr(12) = achar(0)
    ihdr(13) = achar(0)
    call append_chunk_mem(png_bytes, pos, 'IHDR', ihdr, 13)
    call append_chunk_mem(png_bytes, pos, 'IDAT', zbuf, z_len)
    empty_buf(1) = achar(0)
    call append_chunk_mem(png_bytes, pos, 'IEND', empty_buf, 0)
    deallocate(zbuf)
  end subroutine encode_rgb_png_bytes

  subroutine append_chunk_mem(dst, pos, tag, payload, n)
    character(len=1), intent(inout) :: dst(:)
    integer, intent(inout) :: pos
    character(len=4), intent(in) :: tag
    integer, intent(in) :: n
    character(len=1), intent(in) :: payload(:)
    character(len=1) :: hdr(4)
    integer(i64) :: crc

    call put_be32(dst(pos + 1:pos + 4), int(n, i64))
    pos = pos + 4
    hdr(1) = tag(1:1); hdr(2) = tag(2:2); hdr(3) = tag(3:3); hdr(4) = tag(4:4)
    dst(pos + 1:pos + 4) = hdr
    pos = pos + 4
    if (n > 0) then
      dst(pos + 1:pos + n) = payload(1:n)
      pos = pos + n
    end if
    crc = crc32_update(M32, hdr, 4)
    if (n > 0) crc = crc32_update(crc, payload, n)
    crc = ieor(crc, M32)
    call put_be32(dst(pos + 1:pos + 4), crc)
    pos = pos + 4
  end subroutine append_chunk_mem

  ! Flang 22 can delete the original file when cleaning up a failed
  ! OPEN(STATUS='NEW'). Reject known collisions before reaching OPEN.
  ! Keep STATUS='NEW' as the final check if the directory changes.
  subroutine png_disposition(path, new_file, disposition, st)
    character(len=*), intent(in) :: path
    logical, intent(in), optional :: new_file
    character(len=7), intent(out) :: disposition
    type(status_t), intent(out) :: st
    integer :: ios
    logical :: exists

    st = status_ok()
    disposition = 'replace'
    if (.not. present(new_file)) return
    if (.not. new_file) return
    disposition = 'new'
    inquire(file=trim(path), exist=exists, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Cannot check PNG output ' // trim(path))
    else if (exists) then
      st = status_fail(STAT_IO_ERROR, 'PNG output already exists ' // trim(path))
    end if
  end subroutine png_disposition

  !> Write an 8-bit RGB truecolor PNG from rgb(3, width, height) in 0..255.
  !> Row y=1 is the top row of the image.
  subroutine write_rgb_png(path, rgb, width, height, st, description, new_file)
    character(len=*), intent(in), optional :: description
    logical, intent(in), optional :: new_file
    character(len=7) :: disposition
    character(len=1), allocatable :: payload(:)
    character(len=:), allocatable :: metadata
    integer :: i
    character(len=*), intent(in) :: path
    integer, intent(in) :: width, height
    integer, intent(in) :: rgb(3, width, height)
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, z_len
    character(len=1), allocatable :: zbuf(:)
    character(len=1) :: sig(8), ihdr(13), empty_buf(1)

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'write_rgb_png: unsafe or empty output path')
      return
    end if
    if (width < 1 .or. height < 1 .or. width > MAX_PNG_DIM .or. height > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_rgb_png: dimensions out of 1..4096')
      return
    end if

    call encode_rgb_zlib(rgb, width, height, zbuf, z_len)

    call png_disposition(path, new_file, disposition, st)
    if (.not. status_is_ok(st)) return
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='write', status=trim(disposition), iostat=ios)
    if (ios /= 0) then
      deallocate(zbuf)
      st = status_fail(STAT_IO_ERROR, 'write_rgb_png: failed to open ' // trim(path))
      return
    end if

    sig = [achar(137), achar(80), achar(78), achar(71), &
           achar(13), achar(10), achar(26), achar(10)]
    write(u, iostat=ios) sig

    call put_be32(ihdr(1:4), int(width, i64))
    call put_be32(ihdr(5:8), int(height, i64))
    ihdr(9)  = achar(8)  ! bit depth = 8
    ihdr(10) = achar(2)  ! color type = 2 (truecolor RGB)
    ihdr(11) = achar(0)  ! compression = deflate
    ihdr(12) = achar(0)  ! filter = adaptive
    ihdr(13) = achar(0)  ! interlace = none
    if (ios == 0) call write_chunk(u, 'IHDR', ihdr, 13, ios)
    if (ios == 0 .and. present(description)) then
      metadata = 'Description' // achar(0) // trim(description)
      allocate(payload(len(metadata)))
      do i = 1, len(metadata)
        payload(i) = metadata(i:i)
        if (i > 12 .and. (iachar(payload(i)) < 32 .or. iachar(payload(i)) > 126)) payload(i) = '?'
      end do
      call write_chunk(u, 'tEXt', payload, size(payload), ios)
    end if
    if (ios == 0) call write_chunk(u, 'IDAT', zbuf, z_len, ios)
    empty_buf(1) = achar(0)
    if (ios == 0) call write_chunk(u, 'IEND', empty_buf, 0, ios)

    close(u, iostat=cios)
    deallocate(zbuf)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'write_rgb_png: I/O error writing ' // trim(path))
    end if
  end subroutine write_rgb_png

  !> Render a normalized (nx, ny) scalar field with OKLab palette, optional
  !> display optics profile (OLED/CRT/Vector/LCD), crisp pixel scaling, and dark bezel.
  subroutine write_field_png(path, field, nx, ny, theme_id, scale, st, display_profile, new_file)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, theme_id, scale
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    logical, intent(in), optional :: new_file
    integer, allocatable :: img(:, :, :)
    integer :: pad, sc, img_w, img_h, dprof

    st = status_ok()
    if (nx < 1 .or. ny < 1 .or. nx > MAX_PNG_DIM .or. ny > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_field_png: invalid nx or ny')
      return
    end if
    sc = max(1, min(8, scale))
    pad = 10
    if (int(nx, i64) * int(sc, i64) + 2_i64 * int(pad, i64) > int(MAX_PNG_DIM, i64) .or. &
        int(ny, i64) * int(sc, i64) + 2_i64 * int(pad, i64) > int(MAX_PNG_DIM, i64)) then
      st = status_fail(STAT_INVALID_ARG, 'write_field_png: scaled image exceeds MAX_PNG_DIM')
      return
    end if
    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
        dprof = display_profile
      end if
    end if
    img_w = nx * sc + 2 * pad
    img_h = ny * sc + 2 * pad
    allocate(img(3, img_w, img_h))
    call render_field_rgb(field, nx, ny, theme_id, sc, pad, img, st, display_profile=dprof)
    if (status_is_ok(st)) call write_rgb_png(path, img, img_w, img_h, st, new_file=new_file)
    deallocate(img)
  end subroutine write_field_png

  !> Render all OKLab phosphor themes as luminous horizontal bars in one PNG.
  subroutine write_palette_sheet_png(path, st)
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    integer, parameter :: BAR_W = 512, BAR_H = 26, GAP = 10, PAD = 14
    integer :: img_w, img_h, tid, y0, px, py, k
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut

    st = status_ok()
    img_w = BAR_W + 2 * PAD
    img_h = NUM_THEMES * BAR_H + (NUM_THEMES - 1) * GAP + 2 * PAD
    allocate(img(3, img_w, img_h))

    ! Warm charcoal CRT faceplate background.
    img(1, :, :) = 11
    img(2, :, :) = 12
    img(3, :, :) = 11

    do tid = 1, NUM_THEMES
      call palette_init(lut, tid, st)
      if (.not. status_is_ok(st)) then
        deallocate(img)
        return
      end if
      y0 = PAD + (tid - 1) * (BAR_H + GAP)
      do py = y0, y0 + BAR_H - 1
        do px = 1, BAR_W
          k = min(LUT_SIZE - 1, ((px - 1) * (LUT_SIZE - 1)) / (BAR_W - 1))
          img(:, PAD + px, py) = lut%rgb(:, k)
        end do
      end do
      ! Crisp subtle 1-pixel frame around each ramp bar.
      do px = PAD, PAD + BAR_W + 1
        img(:, px, y0 - 1) = [36, 38, 36]
        img(:, px, y0 + BAR_H) = [36, 38, 36]
      end do
      do py = y0 - 1, y0 + BAR_H
        img(:, PAD, py) = [36, 38, 36]
        img(:, PAD + BAR_W + 1, py) = [36, 38, 36]
      end do
    end do

    call write_rgb_png(path, img, img_w, img_h, st)
    deallocate(img)
  end subroutine write_palette_sheet_png

  !> Build RGB frame image for a scalar field (shared by PNG and APNG writers).
  subroutine render_field_rgb(field, nx, ny, theme_id, sc, pad, img, st, display_profile, lut_in)
    integer, intent(in) :: nx, ny, theme_id, sc, pad
    real(sp), intent(in) :: field(nx, ny)
    integer, intent(out) :: img(3, nx * sc + 2 * pad, ny * sc + 2 * pad)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    type(palette_lut_t), intent(in), optional :: lut_in
    type(palette_lut_t) :: lut
    real(sp), allocatable :: opt_f(:, :), opt_t(:, :)
    integer :: img_w, img_h, i, j, sx, sy, px, py, k, dprof
    integer :: bg_col(3), frame_col(3), c(3)
    real(sp) :: scan_gain

    img_w = nx * sc + 2 * pad
    img_h = ny * sc + 2 * pad
    if (present(lut_in)) then
      lut = lut_in
      st = status_ok()
    else
      call palette_init(lut, theme_id, st)
      if (.not. status_is_ok(st)) return
    end if

    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
        dprof = display_profile
      end if
    end if
    if (dprof /= DISPLAY_OLED) then
      allocate(opt_f(nx, ny), opt_t(nx, ny))
      call display_apply_optics(dprof, lut%is_diverging, nx, ny, field, opt_f, opt_t)
    end if

    bg_col = max(0, lut%rgb(:, 0) / 2)
    frame_col = lut%rgb(:, 56)
    do py = 1, img_h
      do px = 1, img_w
        img(:, px, py) = bg_col
      end do
    end do
    do px = pad, img_w - pad + 1
      img(:, px, pad) = frame_col
      img(:, px, img_h - pad + 1) = frame_col
    end do
    do py = pad, img_h - pad + 1
      img(:, pad, py) = frame_col
      img(:, img_w - pad + 1, py) = frame_col
    end do
    do j = 1, ny
      do i = 1, nx
        if (dprof /= DISPLAY_OLED) then
          k = quantize_level(opt_f(i, j))
        else
          k = quantize_level(field(i, j))
        end if
        c = lut%rgb(:, k)
        do sy = 1, sc
          if (dprof == DISPLAY_CRT .and. sc >= 3 .and. sy == sc) then
            scan_gain = 0.94_sp
          else
            scan_gain = 1.0_sp
          end if
          py = pad + (j - 1) * sc + sy
          do sx = 1, sc
            px = pad + (i - 1) * sc + sx
            img(:, px, py) = max(0, min(255, nint(real(c, sp) * scan_gain)))
          end do
        end do
      end do
    end do
    if (allocated(opt_f)) deallocate(opt_f)
    if (allocated(opt_t)) deallocate(opt_t)
  end subroutine render_field_rgb

  !> Paeth predictor for PNG filter type 4 (RFC 2083).
  pure integer function paeth_pred(a, b, c) result(pr)
    integer, intent(in) :: a, b, c
    integer :: p, pa, pb, pc
    p = a + b - c
    pa = abs(p - a)
    pb = abs(p - b)
    pc = abs(p - c)
    if (pa <= pb .and. pa <= pc) then
      pr = a
    else if (pb <= pc) then
      pr = b
    else
      pr = c
    end if
  end function paeth_pred

  !> Encode an RGB image into RFC 1950 zlib + RFC 1951 fixed-Huffman LZ77 deflate
  !> using adaptive PNG None/Sub/Up/Paeth scanline filtering, with automatic
  !> stored-block fallback if incompressible. Zero external libraries.
  subroutine encode_rgb_zlib(rgb, width, height, zbuf, z_len)
    integer, intent(in) :: width, height
    integer, intent(in) :: rgb(3, width, height)
    character(len=1), allocatable, intent(out) :: zbuf(:)
    integer, intent(out) :: z_len

    integer, parameter :: HASH_BITS = 15
    integer, parameter :: HASH_SIZE = 32768
    integer, parameter :: HASH_MASK = HASH_SIZE - 1
    integer, parameter :: DIST_BASE(30) = [ &
         1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, &
         257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, &
         8193, 12289, 16385, 24577]
    integer, parameter :: DIST_EXTRA(30) = [ &
         0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, &
         7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13]

    integer :: head(0:HASH_MASK)
    integer, allocatable :: cur_row(:), prev_row(:)
    integer, allocatable :: f0(:), f1(:), f2(:), f4(:)
    integer(int8), allocatable :: raw_u8(:)
    character(len=1), allocatable :: cbuf(:)
    integer :: y, x, k, row_bytes, row_len, raw_len, nblocks, stored_len
    integer :: a, b, c, best_f, s0, s1_sc, s2_sc, s4_sc, off
    integer :: pos, p, limit, best_len, best_dist, cand_dist, cand_pos, mlen, mlim
    integer :: b0, b1, b2, h, sym, eb, d_idx, lo, hi, mid
    integer :: nbits, b_idx, b_len, bfinal, nlen_val, r_pos, chunk, b_rem, raw_rem
    integer(i64) :: raw_len64, stored_len64, bitbuf, s1, s2, adler
    logical :: overflowed

    row_bytes = 3 * width
    row_len = 1 + row_bytes
    raw_len64 = int(height, i64) * int(row_len, i64)
    raw_len = int(raw_len64)
    nblocks = (raw_len + MAX_STORED_BLOCK - 1) / MAX_STORED_BLOCK
    stored_len64 = 2_i64 + int(nblocks, i64) * 5_i64 + raw_len64 + 4_i64
    stored_len = int(stored_len64)

    allocate(raw_u8(raw_len), cur_row(row_bytes), prev_row(row_bytes), &
         f0(row_bytes), f1(row_bytes), f2(row_bytes), f4(row_bytes))
    prev_row = 0

    ! Step 1: Adaptive PNG scanline filtering (None / Sub / Up / Paeth) + Adler-32.
    s1 = 1_i64
    s2 = 0_i64
    off = 0
    do y = 1, height
      k = 0
      do x = 1, width
        cur_row(k + 1) = max(0, min(255, rgb(1, x, y)))
        cur_row(k + 2) = max(0, min(255, rgb(2, x, y)))
        cur_row(k + 3) = max(0, min(255, rgb(3, x, y)))
        k = k + 3
      end do
      s0 = 0; s1_sc = 0; s2_sc = 0; s4_sc = 0
      do k = 1, row_bytes
        if (k > 3) then
          a = cur_row(k - 3)
          c = prev_row(k - 3)
        else
          a = 0
          c = 0
        end if
        b = prev_row(k)
        f0(k) = cur_row(k)
        f1(k) = iand(cur_row(k) - a, 255)
        f2(k) = iand(cur_row(k) - b, 255)
        f4(k) = iand(cur_row(k) - paeth_pred(a, b, c), 255)
        s0    = s0    + min(f0(k), 256 - f0(k))
        s1_sc = s1_sc + min(f1(k), 256 - f1(k))
        s2_sc = s2_sc + min(f2(k), 256 - f2(k))
        s4_sc = s4_sc + min(f4(k), 256 - f4(k))
      end do
      best_f = 0; k = s0
      if (s1_sc < k) then; best_f = 1; k = s1_sc; end if
      if (s2_sc < k) then; best_f = 2; k = s2_sc; end if
      if (s4_sc < k) then; best_f = 4; end if

      raw_u8(off + 1) = int(best_f, kind=int8)
      select case (best_f)
      case (0)
        do k = 1, row_bytes
          raw_u8(off + 1 + k) = int(merge(f0(k), f0(k) - 256, f0(k) < 128), kind=int8)
        end do
      case (1)
        do k = 1, row_bytes
          raw_u8(off + 1 + k) = int(merge(f1(k), f1(k) - 256, f1(k) < 128), kind=int8)
        end do
      case (2)
        do k = 1, row_bytes
          raw_u8(off + 1 + k) = int(merge(f2(k), f2(k) - 256, f2(k) < 128), kind=int8)
        end do
      case default
        do k = 1, row_bytes
          raw_u8(off + 1 + k) = int(merge(f4(k), f4(k) - 256, f4(k) < 128), kind=int8)
        end do
      end select

      ! Deferred-modulo Adler-32 over this filtered scanline.
      k = 1
      do while (k <= row_len)
        chunk = min(row_len, k + 5551)
        do while (k <= chunk)
          s1 = s1 + int(iand(int(raw_u8(off + k)), 255), i64)
          s2 = s2 + s1
          k = k + 1
        end do
        s1 = mod(s1, ADLER_MOD)
        s2 = mod(s2, ADLER_MOD)
      end do
      prev_row = cur_row
      off = off + row_len
    end do
    deallocate(cur_row, prev_row, f0, f1, f2, f4)
    adler = ior(shiftl(s2, 16), s1)

    ! Step 2: Fast O(1)-probe LZ77 + compile-time Fixed-Huffman stream (dist=1, dist=3, 3-byte hash).
    allocate(cbuf(stored_len))
    cbuf(1) = achar(120)  ! CMF: deflate, 32K window (0x78)
    cbuf(2) = achar(1)    ! FLG: check bits for 0x7801
    pos = 2
    bitbuf = 0_i64
    nbits = 0
    overflowed = .false.
    limit = stored_len - 12

    ! BFINAL = 1, BTYPE = 01 (fixed Huffman) -> 3 bits = 0b011 = 3.
    call put_bits(3, 3)

    head = 0
    p = 1
    do while (p <= raw_len)
      if (pos >= limit) then
        overflowed = .true.
        exit
      end if
      best_len = 0
      best_dist = 0
      mlim = min(258, raw_len - p + 1)
      if (mlim >= 3) then
        b0 = iand(int(raw_u8(p)), 255)
        b1 = iand(int(raw_u8(p + 1)), 255)
        b2 = iand(int(raw_u8(p + 2)), 255)
        h = iand(ieor(shiftl(b0, 7), ieor(shiftl(b1, 3), b2)), HASH_MASK)
        cand_pos = head(h)
        head(h) = p

        ! Candidate 1: dist = 1 (single-byte runs, common after PNG Sub/Up/Paeth).
        if (p > 1) then
          if (raw_u8(p - 1) == raw_u8(p) .and. raw_u8(p) == raw_u8(p + 1) .and. &
              raw_u8(p) == raw_u8(p + 2)) then
            mlen = 3
            do while (mlen < mlim)
              if (raw_u8(p + mlen) /= raw_u8(p)) exit
              mlen = mlen + 1
            end do
            best_len = mlen
            best_dist = 1
          end if
        end if

        ! Candidate 2: dist = 3 (solid RGB triples).
        if (p > 3 .and. best_len < mlim) then
          if (raw_u8(p - 3) == raw_u8(p) .and. raw_u8(p - 2) == raw_u8(p + 1) .and. &
              raw_u8(p - 1) == raw_u8(p + 2)) then
            mlen = 3
            do while (mlen < mlim)
              if (raw_u8(p + mlen - 3) /= raw_u8(p + mlen)) exit
              mlen = mlen + 1
            end do
            if (mlen > best_len) then
              best_len = mlen
              best_dist = 3
            end if
          end if
        end if

        ! Candidate 3: 3-byte hash table match within 32K sliding window.
        if (cand_pos > 0 .and. best_len < mlim) then
          cand_dist = p - cand_pos
          if (cand_dist >= 1 .and. cand_dist <= 32768) then
            if (raw_u8(cand_pos) == raw_u8(p) .and. &
                raw_u8(cand_pos + 1) == raw_u8(p + 1) .and. &
                raw_u8(cand_pos + 2) == raw_u8(p + 2)) then
              mlen = 3
              do while (mlen < mlim)
                if (raw_u8(cand_pos + mlen) /= raw_u8(p + mlen)) exit
                mlen = mlen + 1
              end do
              if (mlen > best_len) then
                best_len = mlen
                best_dist = cand_dist
              end if
            end if
          end if
        end if
      end if

      if (best_len >= 3) then
        sym = FX_LEN_SYM(best_len)
        call put_bits(FX_LIT_CODE(sym), FX_LIT_BITS(sym))
        eb = FX_LEN_EB(best_len)
        if (eb > 0) call put_bits(FX_LEN_EV(best_len), eb)

        ! Binary search distance code 0..29.
        lo = 1; hi = 30
        do while (lo < hi)
          mid = (lo + hi + 1) / 2
          if (DIST_BASE(mid) <= best_dist) then
            lo = mid
          else
            hi = mid - 1
          end if
        end do
        d_idx = lo - 1
        call put_bits(FX_DIST_CODE(d_idx), 5)
        eb = DIST_EXTRA(lo)
        if (eb > 0) call put_bits(best_dist - DIST_BASE(lo), eb)

        ! Update hash for the next byte inside the match to keep chains fresh.
        if (p + 1 <= raw_len - 2) then
          b0 = iand(int(raw_u8(p + 1)), 255)
          b1 = iand(int(raw_u8(p + 2)), 255)
          b2 = iand(int(raw_u8(p + 3)), 255)
          head(iand(ieor(shiftl(b0, 7), ieor(shiftl(b1, 3), b2)), HASH_MASK)) = p + 1
        end if
        p = p + best_len
      else
        sym = iand(int(raw_u8(p)), 255)
        call put_bits(FX_LIT_CODE(sym), FX_LIT_BITS(sym))
        p = p + 1
      end if
    end do

    if (.not. overflowed) then
      ! End-of-block symbol 256 (7 zero bits) + byte flush.
      call put_bits(FX_LIT_CODE(256), FX_LIT_BITS(256))
      if (nbits > 0) then
        pos = pos + 1
        cbuf(pos) = achar(int(iand(bitbuf, 255_i64)))
        bitbuf = 0_i64
        nbits = 0
      end if
      if (pos + 4 < stored_len) then
        call put_be32(cbuf(pos + 1:pos + 4), adler)
        z_len = pos + 4
        allocate(zbuf(z_len))
        zbuf(1:z_len) = cbuf(1:z_len)
        deallocate(cbuf, raw_u8)
        return
      end if
    end if

    ! Fallback: RFC 1951 uncompressed stored blocks (exact worst-case guarantee).
    deallocate(cbuf)
    z_len = stored_len
    allocate(zbuf(z_len))
    zbuf(1) = achar(120)
    zbuf(2) = achar(1)
    pos = 2
    raw_rem = raw_len
    b_rem = 0
    b_idx = 0
    r_pos = 1
    do while (r_pos <= raw_len)
      if (b_rem == 0) then
        b_idx = b_idx + 1
        b_len = min(MAX_STORED_BLOCK, raw_rem)
        bfinal = merge(1, 0, b_idx == nblocks)
        nlen_val = int(ieor(int(b_len, i64), 65535_i64))
        zbuf(pos + 1) = achar(bfinal)
        zbuf(pos + 2) = achar(mod(b_len, 256))
        zbuf(pos + 3) = achar(b_len / 256)
        zbuf(pos + 4) = achar(mod(nlen_val, 256))
        zbuf(pos + 5) = achar(nlen_val / 256)
        pos = pos + 5
        b_rem = b_len
      end if
      chunk = min(b_rem, raw_len - r_pos + 1)
      do k = 1, chunk
        zbuf(pos + k) = achar(iand(int(raw_u8(r_pos + k - 1)), 255))
      end do
      pos = pos + chunk
      r_pos = r_pos + chunk
      b_rem = b_rem - chunk
      raw_rem = raw_rem - chunk
    end do
    call put_be32(zbuf(pos + 1:pos + 4), adler)
    deallocate(raw_u8)
  contains
    subroutine put_bits(val, n)
      integer, intent(in) :: val, n
      bitbuf = ior(bitbuf, shiftl(int(val, i64), nbits))
      nbits = nbits + n
      do while (nbits >= 8)
        pos = pos + 1
        if (pos <= limit + 8) cbuf(pos) = achar(int(iand(bitbuf, 255_i64)))
        bitbuf = shiftr(bitbuf, 8)
        nbits = nbits - 8
      end do
    end subroutine put_bits
  end subroutine encode_rgb_zlib

  !> Start streaming a zero-dependency Animated PNG (APNG) file.
  subroutine apng_begin(aw, path, nx, ny, scale, fps, st, pad, new_file)
    type(apng_writer_t), intent(inout) :: aw
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, scale, fps
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: pad
    logical, intent(in), optional :: new_file
    character(len=7) :: disposition
    integer :: pad_px, sc, img_w, img_h, ios, cios
    character(len=1) :: sig(8), ihdr(13), actl(8)

    if (aw%active) then
      close(aw%unit_no, iostat=cios)
      aw%active = .false.
    end if
    aw%unit_no = -1; aw%nx = 0; aw%ny = 0; aw%scale = 2
    aw%img_w = 0; aw%img_h = 0; aw%fps = 20
    aw%frame_count = 0; aw%seq_num = 0; aw%actl_pos = 0_i64
    aw%cached_theme_id = -1
    aw%path = ''
    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: unsafe or empty output path')
      return
    end if
    if (nx < 1 .or. ny < 1 .or. nx > MAX_PNG_DIM .or. ny > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: invalid nx or ny')
      return
    end if
    pad_px = 8
    if (present(pad)) pad_px = max(0, min(32, pad))
    sc = max(1, min(4, scale))
    img_w = nx * sc + 2 * pad_px
    img_h = ny * sc + 2 * pad_px
    if (img_w > MAX_PNG_DIM .or. img_h > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: image exceeds MAX_PNG_DIM')
      return
    end if

    call png_disposition(path, new_file, disposition, st)
    if (.not. status_is_ok(st)) return
    open(newunit=aw%unit_no, file=trim(path), access='stream', form='unformatted', &
         action='readwrite', status=trim(disposition), iostat=ios)
    if (ios /= 0) then
      aw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'apng_begin: cannot open ' // trim(path))
      return
    end if

    sig = [achar(137), achar(80), achar(78), achar(71), &
           achar(13), achar(10), achar(26), achar(10)]
    write(aw%unit_no, iostat=ios) sig

    call put_be32(ihdr(1:4), int(img_w, i64))
    call put_be32(ihdr(5:8), int(img_h, i64))
    ihdr(9)  = achar(8)
    ihdr(10) = achar(2)
    ihdr(11) = achar(0)
    ihdr(12) = achar(0)
    ihdr(13) = achar(0)
    if (ios == 0) call write_chunk(aw%unit_no, 'IHDR', ihdr, 13, ios)

    ! Record acTL stream offset (1-based: 8 sig + 25 IHDR = 33 -> pos 34) and write placeholder.
    inquire(unit=aw%unit_no, pos=aw%actl_pos)
    call put_be32(actl(1:4), 0_i64)  ! num_frames patched in apng_finish
    call put_be32(actl(5:8), 0_i64)  ! num_plays = 0 (infinite loop)
    if (ios == 0) call write_chunk(aw%unit_no, 'acTL', actl, 8, ios)

    if (ios /= 0) then
      close(aw%unit_no, iostat=ios)
      aw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'apng_begin: header write error')
      return
    end if

    aw%active = .true.
    aw%nx = nx; aw%ny = ny; aw%scale = sc
    aw%img_w = img_w; aw%img_h = img_h
    aw%fps = max(1, min(60, fps))
    aw%frame_count = 0
    aw%seq_num = 0
    aw%path = trim(path)
  end subroutine apng_begin

  !> Append one rendered scalar field frame to an open APNG stream.
  subroutine apng_add_field_frame(aw, field, theme_id, st, display_profile)
    type(apng_writer_t), intent(inout) :: aw
    real(sp), intent(in) :: field(aw%nx, aw%ny)
    integer, intent(in) :: theme_id
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    integer, parameter :: PAD = 8
    integer, allocatable :: img(:, :, :)
    character(len=1), allocatable :: zbuf(:), fdat(:)
    character(len=1) :: fctl(26)
    integer :: z_len, ios, dprof

    st = status_ok()
    if (.not. aw%active) then
      st = status_fail(STAT_INVALID_ARG, 'apng_add_field_frame: writer not active')
      return
    end if
    dprof = DISPLAY_OLED
    if (present(display_profile)) dprof = display_profile

    if (theme_id /= aw%cached_theme_id) then
      call palette_init(aw%cached_lut, theme_id, st)
      if (.not. status_is_ok(st)) return
      aw%cached_theme_id = theme_id
    end if
    allocate(img(3, aw%img_w, aw%img_h))
    call render_field_rgb(field, aw%nx, aw%ny, theme_id, aw%scale, PAD, img, st, &
         display_profile=dprof, lut_in=aw%cached_lut)
    if (.not. status_is_ok(st)) then
      deallocate(img)
      return
    end if
    call encode_rgb_zlib(img, aw%img_w, aw%img_h, zbuf, z_len)
    deallocate(img)

    ! Write fcTL chunk (26 bytes).
    call put_be32(fctl(1:4),   int(aw%seq_num, i64))
    call put_be32(fctl(5:8),   int(aw%img_w, i64))
    call put_be32(fctl(9:12),  int(aw%img_h, i64))
    call put_be32(fctl(13:16), 0_i64)
    call put_be32(fctl(17:20), 0_i64)
    call put_be16(fctl(21:22), 1)
    call put_be16(fctl(23:24), aw%fps)
    fctl(25) = achar(0)  ! dispose_op = NONE
    fctl(26) = achar(0)  ! blend_op = SOURCE
    aw%seq_num = aw%seq_num + 1

    ios = 0
    call write_chunk(aw%unit_no, 'fcTL', fctl, 26, ios)
    if (ios == 0) then
      if (aw%frame_count == 0) then
        call write_chunk(aw%unit_no, 'IDAT', zbuf, z_len, ios)
      else
        allocate(fdat(4 + z_len))
        call put_be32(fdat(1:4), int(aw%seq_num, i64))
        fdat(5:4 + z_len) = zbuf(1:z_len)
        aw%seq_num = aw%seq_num + 1
        call write_chunk(aw%unit_no, 'fdAT', fdat, 4 + z_len, ios)
        deallocate(fdat)
      end if
    end if
    deallocate(zbuf)

    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'apng_add_field_frame: write error')
      return
    end if
    aw%frame_count = aw%frame_count + 1
  end subroutine apng_add_field_frame

  !> Append one pre-rendered 24-bit RGB frame (3, img_w, img_h) to an open APNG stream.
  subroutine apng_add_rgb_frame(aw, rgb, st)
    type(apng_writer_t), intent(inout) :: aw
    integer, intent(in) :: rgb(:, :, :)
    type(status_t), intent(out) :: st
    character(len=1), allocatable :: zbuf(:), fdat(:)
    character(len=1) :: fctl(26)
    integer :: z_len, ios

    st = status_ok()
    if (.not. aw%active) then
      st = status_fail(STAT_INVALID_ARG, 'apng_add_rgb_frame: writer not active')
      return
    end if
    if (size(rgb, 1) /= 3 .or. size(rgb, 2) /= aw%img_w .or. size(rgb, 3) /= aw%img_h) then
      st = status_fail(STAT_INVALID_ARG, 'apng_add_rgb_frame: RGB dimensions do not match APNG canvas')
      return
    end if

    call encode_rgb_zlib(rgb, aw%img_w, aw%img_h, zbuf, z_len)
    call put_be32(fctl(1:4),   int(aw%seq_num, i64))
    call put_be32(fctl(5:8),   int(aw%img_w, i64))
    call put_be32(fctl(9:12),  int(aw%img_h, i64))
    call put_be32(fctl(13:16), 0_i64)
    call put_be32(fctl(17:20), 0_i64)
    call put_be16(fctl(21:22), 1)
    call put_be16(fctl(23:24), aw%fps)
    fctl(25) = achar(0)
    fctl(26) = achar(0)
    aw%seq_num = aw%seq_num + 1

    ios = 0
    call write_chunk(aw%unit_no, 'fcTL', fctl, 26, ios)
    if (ios == 0) then
      if (aw%frame_count == 0) then
        call write_chunk(aw%unit_no, 'IDAT', zbuf, z_len, ios)
      else
        allocate(fdat(4 + z_len))
        call put_be32(fdat(1:4), int(aw%seq_num, i64))
        fdat(5:4 + z_len) = zbuf(1:z_len)
        aw%seq_num = aw%seq_num + 1
        call write_chunk(aw%unit_no, 'fdAT', fdat, 4 + z_len, ios)
        deallocate(fdat)
      end if
    end if
    deallocate(zbuf)

    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'apng_add_rgb_frame: write error')
      return
    end if
    aw%frame_count = aw%frame_count + 1
  end subroutine apng_add_rgb_frame

  !> Finalize APNG: write IEND, patch acTL frame count + CRC-32, and close stream.
  subroutine apng_finish(aw, st)
    type(apng_writer_t), intent(inout) :: aw
    type(status_t), intent(out) :: st
    character(len=1) :: empty_buf(1), actl(8), len_b(4), crc_b(4), crc_in(12)
    integer(i64) :: crc
    integer :: ios, cios, i

    st = status_ok()
    if (.not. aw%active) return

    if (aw%frame_count < 1) then
      close(aw%unit_no, status='delete', iostat=cios)
      aw%unit_no = -1
      aw%active = .false.
      st = status_fail(STAT_INVALID_ARG, 'apng_finish: zero frames recorded')
      return
    end if

    ios = 0
    empty_buf(1) = achar(0)
    call write_chunk(aw%unit_no, 'IEND', empty_buf, 0, ios)

    ! Patch acTL at saved stream offset with final frame_count and exact CRC-32.
    if (ios == 0) then
      call put_be32(len_b, 8_i64)
      call put_be32(actl(1:4), int(aw%frame_count, i64))
      call put_be32(actl(5:8), 0_i64)
      crc_in(1) = 'a'; crc_in(2) = 'c'; crc_in(3) = 'T'; crc_in(4) = 'L'
      do i = 1, 8
        crc_in(4 + i) = actl(i)
      end do
      crc = crc32_bytes(crc_in, 12)
      call put_be32(crc_b, crc)
      write(aw%unit_no, pos=aw%actl_pos, iostat=ios) len_b
      if (ios == 0) write(aw%unit_no, iostat=ios) crc_in
      if (ios == 0) write(aw%unit_no, iostat=ios) crc_b
    end if

    close(aw%unit_no, iostat=cios)
    aw%unit_no = -1
    aw%active = .false.
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'apng_finish: I/O error finalizing ' // trim(aw%path))
    end if
  end subroutine apng_finish

  !> Pure-Fortran PNG / APNG verifier: checks 8-byte signature, every chunk's
  !> IEEE 802.3 CRC-32, IHDR dimensions, optional acTL/fcTL sequence, and IEND.
  subroutine verify_png_file(path, width, height, n_frames, st)
    character(len=*), intent(in) :: path
    integer, intent(out) :: width, height, n_frames
    type(status_t), intent(out) :: st
    integer(i64), parameter :: MAX_VERIFY_BYTES = 268435456_i64
    integer(i64) :: fsize
    integer :: u, ios

    width = 0; height = 0; n_frames = 0
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'verify_png_file: unsafe path')
      return
    end if
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: cannot open file')
      return
    end if
    inquire(unit=u, size=fsize, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: cannot inquire file')
    else if (fsize < 33_i64 .or. fsize > MAX_VERIFY_BYTES) then
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: truncated or oversized PNG file')
    else
      call verify_png_stream(u, fsize, width, height, n_frames, st)
    end if
    close(u, iostat=ios)
    if (ios /= 0) st = status_fail(STAT_IO_ERROR, 'verify_png_file: close failure')
  end subroutine verify_png_file

  !> Check PNG chunk structure without inflating image data. Keep only the
  !> prefix needed for control fields and stream the rest through CRC-32.
  subroutine verify_png_stream(u, fsize, width, height, n_frames, st)
    integer, intent(in) :: u
    integer(i64), intent(in) :: fsize
    integer, intent(inout) :: width, height, n_frames
    type(status_t), intent(out) :: st
    integer :: ios, n, depth, color
    integer(i64) :: left, clen, remaining, crc, count, declared, seq, fw, fh, x0, y0
    character(len=1) :: head(8), data(26), block(32768), check(4)
    character(len=4) :: tag
    character(len=*), parameter :: LETTERS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
    logical :: palette, idat, idat_done, image_data, uses_fdat, frame_data

    st = status_fail(STAT_IO_ERROR, 'verify_png_file: read failure')
    read(u, iostat=ios) head
    if (ios /= 0) return
    if (any(head /= [achar(137), 'P', 'N', 'G', achar(13), achar(10), achar(26), achar(10)])) then
      st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid PNG signature')
      return
    end if
    left = fsize - 8_i64
    declared = -1; count = 0; seq = 0
    depth = 0; color = 0
    palette = .false.; idat = .false.; idat_done = .false.; image_data = .false.
    uses_fdat = .false.; frame_data = .false.
    do while (left >= 12)
      read(u, iostat=ios) head
      if (ios /= 0) return
      clen = get_be32(head(:4))
      if (clen > left - 12) then
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: truncated chunk'); return
      end if
      tag = head(5) // head(6) // head(7) // head(8)
      n = min(size(data), int(clen))
      if (n > 0) read(u, iostat=ios) data(:n)
      if (ios /= 0) return
      crc = crc32_update(M32, head(5:8), 4)
      if (n > 0) crc = crc32_update(crc, data(:n), n)
      remaining = clen - n
      do while (remaining > 0)
        n = min(size(block), int(remaining))
        read(u, iostat=ios) block(:n)
        if (ios /= 0) return
        crc = crc32_update(crc, block(:n), n)
        remaining = remaining - n
      end do
      read(u, iostat=ios) check
      if (ios /= 0) return
      if (get_be32(check) /= ieor(crc, M32)) then
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: CRC-32 mismatch on ' // safe_chunk_tag(tag)); return
      end if
      left = left - 12 - clen
      if (verify(tag, LETTERS) /= 0) then
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid chunk name'); return
      end if
      if (width == 0 .and. tag /= 'IHDR') then
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: IHDR must be first chunk'); return
      end if
      if (idat .and. tag /= 'IDAT') idat_done = .true.
      select case (tag)
      case ('IHDR')
        if (width /= 0 .or. clen /= 13) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad or duplicate IHDR'); return
        end if
        fw = get_be32(data(1:4)); fh = get_be32(data(5:8))
        if (fw < 1 .or. fh < 1 .or. fw > 16384 .or. fh > 16384) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid IHDR dims'); return
        end if
        depth = iachar(data(9)); color = iachar(data(10))
        if (.not. any(depth == [1, 2, 4, 8, 16]) .or. .not. any(color == [0, 2, 3, 4, 6]) .or. &
            (color == 3 .and. depth == 16) .or. (color /= 0 .and. color /= 3 .and. depth < 8) .or. &
            iachar(data(11)) /= 0 .or. iachar(data(12)) /= 0 .or. iachar(data(13)) > 1) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid IHDR encoding'); return
        end if
        width = int(fw); height = int(fh)
      case ('PLTE')
        if (palette .or. idat .or. color == 0 .or. color == 4 .or. clen == 0 .or. clen > 768 .or. &
            mod(clen, 3_i64) /= 0 .or. (color == 3 .and. clen > 3 * 2**depth)) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid palette'); return
        end if
        palette = .true.
      case ('acTL')
        if (clen /= 8 .or. declared >= 0 .or. idat) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad acTL placement/len'); return
        end if
        declared = get_be32(data(:4))
        if (declared < 1 .or. declared > 1000000) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid frame count'); return
        end if
      case ('fcTL')
        if (clen /= 26 .or. declared < 0 .or. (count > 0 .and. .not. frame_data)) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fcTL or incomplete frame'); return
        end if
        if (get_be32(data(:4)) /= seq) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fcTL seq'); return
        end if
        fw = get_be32(data(5:8)); fh = get_be32(data(9:12))
        x0 = get_be32(data(13:16)); y0 = get_be32(data(17:20))
        if (fw == 0 .or. fh == 0 .or. x0 + fw > width .or. y0 + fh > height .or. &
            (.not. idat .and. (fw /= width .or. fh /= height)) .or. &
            iachar(data(25)) > 2 .or. iachar(data(26)) > 1) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid frame rectangle or operation'); return
        end if
        ! A control before IDAT includes the default image in the animation.
        ! Controls after IDAT always require their own frame data.
        uses_fdat = idat
        frame_data = .false.
        count = count + 1; seq = seq + 1
      case ('fdAT')
        if (clen < 4 .or. .not. uses_fdat) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fdAT placement/len'); return
        end if
        if (get_be32(data(:4)) /= seq) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fdAT seq'); return
        end if
        seq = seq + 1
        if (clen > 4) frame_data = .true.
      case ('IDAT')
        if (idat_done .or. (color == 3 .and. .not. palette)) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: misplaced IDAT or missing palette'); return
        end if
        idat = .true.
        if (clen > 0) image_data = .true.
        if (count > 0) frame_data = image_data
      case ('IEND')
        if (clen /= 0 .or. left /= 0 .or. .not. image_data) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad IEND, trailing bytes or missing image data'); return
        end if
        if (declared >= 0 .and. (count /= declared .or. .not. frame_data)) then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: frame count mismatch or missing frame data'); return
        end if
        n_frames = max(1, int(count))
        st = status_ok()
        return
      case default
        if (tag(1:1) <= 'Z') then
          st = status_fail(STAT_INVALID_ARG, 'verify_png_file: unknown critical chunk ' // tag); return
        end if
      end select
    end do
    st = status_fail(STAT_INVALID_ARG, 'verify_png_file: missing IEND')
  end subroutine verify_png_stream

  pure function safe_chunk_tag(tag) result(out)
    character(len=4), intent(in) :: tag
    character(len=4) :: out
    integer :: i, ic
    do i = 1, 4
      ic = iachar(tag(i:i))
      if (ic >= 32 .and. ic <= 126) then
        out(i:i) = tag(i:i)
      else
        out(i:i) = '?'
      end if
    end do
  end function safe_chunk_tag

  pure subroutine put_be16(dst, val)
    character(len=1), intent(out) :: dst(2)
    integer, intent(in) :: val
    dst(1) = achar(iand(shiftr(val, 8), 255))
    dst(2) = achar(iand(val, 255))
  end subroutine put_be16

  pure function get_be32(src) result(val)
    character(len=1), intent(in) :: src(4)
    integer(i64) :: val
    val = ior(ior(shiftl(int(iachar(src(1)), i64), 24), &
                  shiftl(int(iachar(src(2)), i64), 16)), &
              ior(shiftl(int(iachar(src(3)), i64),  8), &
                  int(iachar(src(4)), i64)))
  end function get_be32

  pure subroutine put_be32(dst, val)
    character(len=1), intent(out) :: dst(4)
    integer(i64), intent(in) :: val

    dst(1) = achar(int(iand(shiftr(val, 24), 255_i64)))
    dst(2) = achar(int(iand(shiftr(val, 16), 255_i64)))
    dst(3) = achar(int(iand(shiftr(val,  8), 255_i64)))
    dst(4) = achar(int(iand(val,             255_i64)))
  end subroutine put_be32

  !> Render a 100% pure-Fortran HiDPI showcase PNG of the 2026+ swirltran Studio UI:
  !> silky bilinear OKLab fluid canvas, frosted-glass backdrop-blurred Command Palette,
  !> anti-aliased SDF geometric monospace typography, keycap pills, and Studio Status Bar.
  subroutine write_studio_tui_png(path, field, nx, ny, theme_id, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, theme_id
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    integer, parameter :: FW = 960, FH = 576, BAR_H = 36
    integer, parameter :: IMG_W = FW, IMG_H = FH + BAR_H
    type(palette_lut_t) :: lut
    integer, allocatable :: img(:, :, :), blur_bg(:, :, :)
    integer :: x, y, k, ix0, iy0, ix1, iy1, idx, rgb(3), v_r, v_g, v_b
    integer :: cx0, cy0, cw, ch, px_cur, py_cur, ry, by, tab_y
    real(sp) :: fx, fy, tx, ty, val, vig, scan_f, dx_n, dy_n
    real(sp) :: adv_x, text_w, rx_right, pill_w
    integer :: acc(3), acc_hi(3), glow_c(3), mid(3), bg_glass(3), bg_bar(3)
    integer :: txt_hi(3), txt_dim(3), txt_mute(3), dark_fg(3), div_c(3), key_bg(3), key_bd(3), key_fg(3)
    character(len=5) :: s_num(8)
    character(len=28) :: s_names(8)
    character(len=18) :: s_tags(8)

    st = status_ok()
    if (nx < 16 .or. ny < 16) then
      st = status_fail(STAT_INVALID_ARG, 'write_studio_tui_png: grid too small')
      return
    end if
    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    allocate(img(3, IMG_W, IMG_H))

    ! 1. Smooth bilinear upsampling of fluid field with OKLab LUT + subtle OLED cinema optics.
    do y = 1, FH
      fy = 1.0_sp + real(y - 1, sp) * real(ny - 1, sp) / real(FH - 1, sp)
      iy0 = max(1, min(ny, int(fy)))
      iy1 = min(ny, iy0 + 1)
      ty = fy - real(iy0, sp)
      dy_n = (real(y, sp) / real(FH, sp) - 0.5_sp) * 2.0_sp
      if (mod(y, 2) == 0) then
        scan_f = 0.975_sp
      else
        scan_f = 1.0_sp
      end if
      do x = 1, FW
        fx = 1.0_sp + real(x - 1, sp) * real(nx - 1, sp) / real(FW - 1, sp)
        ix0 = max(1, min(nx, int(fx)))
        ix1 = min(nx, ix0 + 1)
        tx = fx - real(ix0, sp)
        val = (1.0_sp - tx) * (1.0_sp - ty) * field(ix0, iy0) + &
              tx            * (1.0_sp - ty) * field(ix1, iy0) + &
              (1.0_sp - tx) * ty            * field(ix0, iy1) + &
              tx            * ty            * field(ix1, iy1)
        idx = quantize_level(val)
        rgb = lut%rgb(:, idx)
        dx_n = (real(x, sp) / real(FW, sp) - 0.5_sp) * 2.0_sp
        vig = max(0.76_sp, 1.0_sp - 0.14_sp * (dx_n * dx_n * 0.7_sp + dy_n * dy_n * 0.9_sp))
        v_r = max(0, min(255, nint(real(rgb(1), sp) * vig * scan_f)))
        v_g = max(0, min(255, nint(real(rgb(2), sp) * vig * scan_f)))
        v_b = max(0, min(255, nint(real(rgb(3), sp) * vig * scan_f)))
        img(1, x, y) = v_r
        img(2, x, y) = v_g
        img(3, x, y) = v_b
      end do
    end do

    ! Cohesive luminous phosphor-amber + obsidian 2026+ UI palette.
    acc      = [246, 178,  66]
    acc_hi   = [255, 212, 126]
    glow_c   = [232, 134,  34]
    mid      = [194, 140,  72]
    bg_glass = [ 10,  12,  18]
    bg_bar   = [  9,  11,  16]
    txt_hi   = [236, 239, 246]
    txt_dim  = [148, 155, 172]
    txt_mute = [116, 124, 142]
    dark_fg  = [ 14,  12,  10]
    div_c    = [ 42,  46,  58]
    key_bg   = [ 23,  27,  37]
    key_bd   = [ 58,  64,  80]
    key_fg   = [206, 212, 224]

    ! Bottom Studio Status Bar base + crisp hairline separator.
    do y = FH + 1, IMG_H
      do x = 1, IMG_W
        img(:, x, y) = bg_bar
      end do
    end do
    do x = 1, IMG_W
      img(:, x, FH + 1) = div_c
    end do

    ! 2. Floating Command Palette geometry (centered in live fluid viewport).
    cw = 636
    ch = 408
    cx0 = (FW - cw) / 2
    cy0 = (FH - ch) / 2

    ! Frosted-glass backdrop blur (3-pass separable box blur over modal region).
    allocate(blur_bg(3, cw, ch))
    do y = 1, ch
      do x = 1, cw
        blur_bg(:, x, y) = img(:, cx0 + x - 1, cy0 + y - 1)
      end do
    end do
    call box_blur_rgb(blur_bg, cw, ch, 11)
    call box_blur_rgb(blur_bg, cw, ch, 11)
    call box_blur_rgb(blur_bg, cw, ch, 9)

    ! Soft elevated multi-layer drop shadow behind modal.
    call draw_rrect_shadow(img, IMG_W, IMG_H, real(cx0, sp), real(cy0 + 14, sp), &
         real(cw, sp), real(ch, sp), 14.0_sp, 28.0_sp, 0.56_sp)
    call draw_rrect_shadow(img, IMG_W, IMG_H, real(cx0, sp), real(cy0 + 4, sp), &
         real(cw, sp), real(ch, sp), 14.0_sp, 10.0_sp, 0.30_sp)

    ! Composite frosted-glass obsidian panel + subtle vertical sheen + top highlight + crisp border.
    call draw_frosted_panel(img, IMG_W, IMG_H, blur_bg, cx0, cy0, cw, ch, 14.0_sp, bg_glass, mid, acc)
    deallocate(blur_bg)

    ! 3. Modal Header: glowing amber dot + "swirltran studio" + version badge + [Esc] pill.
    call draw_glow_dot(img, IMG_W, IMG_H, real(cx0 + 27, sp), real(cy0 + 29, sp), 4.2_sp, 12.0_sp, acc_hi, glow_c)
    px_cur = cx0 + 42
    py_cur = cy0 + 22
    call draw_sdf_text(img, IMG_W, IMG_H, real(px_cur, sp), real(py_cur, sp), 13.5_sp, 0.088_sp, &
         'swirltran', txt_hi, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, real(px_cur, sp) + adv_x + 8.0_sp, real(py_cur, sp), &
         13.5_sp, 0.068_sp, 'studio', acc, adv_x)
    ! Version pill badge.
    text_w = measure_sdf_text('v1.7', 9.5_sp)
    pill_w = text_w + 14.0_sp
    call draw_sdf_rrect(img, IMG_W, IMG_H, real(cx0 + 42, sp) + measure_sdf_text('swirltran', 13.5_sp) + &
         8.0_sp + adv_x + 12.0_sp, real(cy0 + 20, sp), pill_w, 18.0_sp, 5.0_sp, key_bg, 0.95_sp, key_bd, 0.80_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 42, sp) + measure_sdf_text('swirltran', 13.5_sp) + &
         8.0_sp + adv_x + 19.0_sp, real(cy0 + 24, sp), 9.5_sp, 0.068_sp, 'v1.7', txt_dim, text_w)
    ! Top-right [Esc] keycap pill.
    text_w = measure_sdf_text('Esc', 10.0_sp)
    pill_w = text_w + 16.0_sp
    call draw_sdf_rrect(img, IMG_W, IMG_H, real(cx0 + cw - 22, sp) - pill_w, real(cy0 + 19, sp), &
         pill_w, 20.0_sp, 5.0_sp, key_bg, 0.96_sp, key_bd, 0.85_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + cw - 22, sp) - pill_w + 8.0_sp, real(cy0 + 24, sp), &
         10.0_sp, 0.072_sp, 'Esc', key_fg, text_w)

    ! 4. Tab Strip: active luminous amber pill [1  Scenes] + clean ghost tabs [2  Look & Optics] [3  Controls].
    tab_y = cy0 + 52
    text_w = measure_sdf_text('1  Scenes', 11.2_sp)
    pill_w = text_w + 24.0_sp
    call draw_sdf_rrect(img, IMG_W, IMG_H, real(cx0 + 20, sp), real(tab_y, sp), pill_w, 26.0_sp, &
         7.0_sp, acc, 0.98_sp, acc_hi, 0.55_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 32, sp), real(tab_y + 7, sp), 11.2_sp, 0.090_sp, &
         '1  Scenes', dark_fg, text_w)

    px_cur = cx0 + 20 + nint(pill_w) + 18
    call draw_sdf_text(img, IMG_W, IMG_H, real(px_cur, sp), real(tab_y + 7, sp), 11.2_sp, 0.068_sp, &
         '2  Look & Optics', txt_dim, adv_x)
    px_cur = px_cur + nint(adv_x) + 26
    call draw_sdf_text(img, IMG_W, IMG_H, real(px_cur, sp), real(tab_y + 7, sp), 11.2_sp, 0.068_sp, &
         '3  Controls', txt_dim, adv_x)

    ! Subtle hairline beneath tabs.
    do x = cx0 + 1, cx0 + cw - 2
      call blend_pixel(img, IMG_W, IMG_H, x, cy0 + 88, div_c, 0.85_sp)
    end do

    ! 5. 8 Curated Scenes with mixed-case typography and luminous amber glass active row.
    s_num(1) = 'II.';  s_names(1) = 'Kelvin-Helmholtz Billows'; s_tags(1) = 'shear ~ thermal'
    s_num(2) = 'VI.';  s_names(2) = 'Fujiwhara Cyclone Merger'; s_tags(2) = 'vortex ~ p31'
    s_num(3) = 'IX.';  s_names(3) = 'Gulf Stream Double-Gyre';  s_tags(3) = 'ocean ~ thermal'
    s_num(4) = 'X.';   s_names(4) = 'Jupiter Zonal Jets & GRS'; s_tags(4) = 'planet ~ amber'
    s_num(5) = 'XII.'; s_names(5) = 'Lattice Boltzmann D2Q9';   s_tags(5) = 'kinetic ~ p39'
    s_num(6) = 'XIII.';s_names(6) = 'Thermal Lava Lamp';        s_tags(6) = '2-phase ~ thermal'
    s_num(7) = 'XIV.'; s_names(7) = '3D Vortex Rings (D3Q19)';  s_tags(7) = 'volume ~ ice'
    s_num(8) = 'XV.';  s_names(8) = 'Mach-3 Bow Shock (Euler)'; s_tags(8) = 'shock ~ schlieren'

    do k = 1, 8
      ry = cy0 + 98 + (k - 1) * 33
      if (k == 6) then
        ! Translucent glowing amber glass selection bar + 3px phosphor left accent pill.
        call draw_sdf_rrect(img, IMG_W, IMG_H, real(cx0 + 14, sp), real(ry - 4, sp), &
             real(cw - 28, sp), 29.0_sp, 7.0_sp, acc, 0.16_sp, acc, 0.52_sp)
        call draw_sdf_rrect(img, IMG_W, IMG_H, real(cx0 + 17, sp), real(ry + 1, sp), &
             3.5_sp, 19.0_sp, 1.8_sp, acc_hi, 1.0_sp, acc_hi, 0.0_sp)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 27, sp), real(ry + 5, sp), 12.0_sp, 0.092_sp, &
             '>', acc_hi, adv_x)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 44, sp), real(ry + 5, sp), 11.8_sp, 0.086_sp, &
             trim(s_num(k)), acc, adv_x)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 92, sp), real(ry + 5, sp), 12.0_sp, 0.088_sp, &
             trim(s_names(k)), acc_hi, adv_x)
        text_w = measure_sdf_text(trim(s_tags(k)), 10.8_sp)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + cw - 26, sp) - text_w, real(ry + 6, sp), &
             10.8_sp, 0.076_sp, trim(s_tags(k)), acc, adv_x)
      else
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 44, sp), real(ry + 5, sp), 11.6_sp, 0.068_sp, &
             trim(s_num(k)), txt_mute, adv_x)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + 92, sp), real(ry + 5, sp), 11.8_sp, 0.068_sp, &
             trim(s_names(k)), txt_hi, adv_x)
        text_w = measure_sdf_text(trim(s_tags(k)), 10.6_sp)
        call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + cw - 26, sp) - text_w, real(ry + 6, sp), &
             10.6_sp, 0.065_sp, trim(s_tags(k)), txt_mute, adv_x)
      end if
    end do

    ! 6. Modal Footer divider + clean keycap hints.
    do x = cx0 + 1, cx0 + cw - 2
      call blend_pixel(img, IMG_W, IMG_H, x, cy0 + ch - 40, div_c, 0.85_sp)
    end do
    rx_right = real(cx0 + 20, sp)
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(cy0 + ch - 29, sp), '^`', 'Select', &
         9.8_sp, key_bg, key_bd, key_fg, txt_dim)
    rx_right = rx_right + 16.0_sp
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(cy0 + ch - 29, sp), 'Enter', 'Apply', &
         9.8_sp, key_bg, key_bd, key_fg, txt_dim)
    rx_right = rx_right + 16.0_sp
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(cy0 + ch - 29, sp), 'Tab', 'Switch', &
         9.8_sp, key_bg, key_bd, key_fg, txt_dim)
    text_w = measure_sdf_text('Click / Esc close', 9.8_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(cx0 + cw - 20, sp) - text_w, real(cy0 + ch - 24, sp), &
         9.8_sp, 0.068_sp, 'Click / Esc close', mid, adv_x)

    ! 7. Bottom Studio Status Bar (sleek, aligned, glowing live indicator + keycap pills).
    by = FH + 18
    call draw_glow_dot(img, IMG_W, IMG_H, 20.0_sp, real(by, sp), 3.8_sp, 10.0_sp, acc_hi, glow_c)
    rx_right = 34.0_sp
    call draw_sdf_text(img, IMG_W, IMG_H, rx_right, real(by - 5, sp), 11.2_sp, 0.086_sp, &
         'X. Jupiter Zonal Jets', acc_hi, adv_x)
    rx_right = rx_right + adv_x + 12.0_sp
    call draw_sdf_text(img, IMG_W, IMG_H, rx_right, real(by - 5, sp), 11.0_sp, 0.068_sp, &
         '~', txt_mute, adv_x)
    rx_right = rx_right + adv_x + 12.0_sp
    call draw_sdf_text(img, IMG_W, IMG_H, rx_right, real(by - 5, sp), 10.8_sp, 0.070_sp, &
         'amber ~ oled ~ drifters', mid, adv_x)
    rx_right = rx_right + adv_x + 18.0_sp

    ! Smooth anti-aliased pill progress gauge.
    call draw_sdf_rrect(img, IMG_W, IMG_H, rx_right, real(by - 2, sp), 66.0_sp, 5.0_sp, 2.5_sp, &
         [34, 38, 48], 1.0_sp, [34, 38, 48], 0.0_sp)
    call draw_sdf_rrect(img, IMG_W, IMG_H, rx_right, real(by - 2, sp), 42.0_sp, 5.0_sp, 2.5_sp, &
         acc, 1.0_sp, acc_hi, 0.35_sp)

    ! Right-aligned status bar keycap hints.
    pill_w = measure_keycap_hint('Tab', 'Menu', 9.6_sp) + 12.0_sp + &
             measure_keycap_hint('{}', 'Scene', 9.6_sp) + 12.0_sp + &
             measure_keycap_hint('Space', 'Pause', 9.6_sp) + 12.0_sp + &
             measure_keycap_hint('?', 'Help', 9.6_sp)
    rx_right = real(IMG_W - 18, sp) - pill_w
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(by - 10, sp), 'Tab', 'Menu', &
         9.6_sp, key_bg, key_bd, key_fg, txt_dim)
    rx_right = rx_right + 12.0_sp
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(by - 10, sp), '{}', 'Scene', &
         9.6_sp, key_bg, key_bd, key_fg, txt_dim)
    rx_right = rx_right + 12.0_sp
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(by - 10, sp), 'Space', 'Pause', &
         9.6_sp, key_bg, key_bd, key_fg, txt_dim)
    rx_right = rx_right + 12.0_sp
    call draw_keycap_hint(img, IMG_W, IMG_H, rx_right, real(by - 10, sp), '?', 'Help', &
         9.6_sp, key_bg, key_bd, key_fg, txt_dim)

    call write_rgb_png(path, img, IMG_W, IMG_H, st)
    deallocate(img)
  end subroutine write_studio_tui_png

  !> Render a HiDPI / 1080p / 4K smooth Catmull-Rom cinema PNG with linear-light
  !> OKLab interpolation, Interleaved Gradient Noise dithering, optional display
  !> optics (OLED/CRT/Vector/LCD), subtle cinema vignette, and translucent placard.
  subroutine write_cinema_png(path, field, nx, ny, theme_id, out_w, out_h, title, subtitle, st, display_profile)
    character(len=*), intent(in) :: path, title, subtitle
    integer, intent(in) :: nx, ny, theme_id, out_w, out_h
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    type(palette_lut_t) :: lut
    integer, allocatable :: img(:, :, :), ix_tab(:), iy_tab(:)
    real(sp), allocatable :: tx_tab(:), dx2_tab(:), opt_f(:, :), opt_t(:, :)
    integer :: x, y, iy0, iy1, iym1, iyp2, ix0, ix1, ixm1, ixp2, dprof
    real(sp) :: fy, ty, val, dy_n, vig, sc_txt, pad_x, pad_y, bw, bh, tw1, tw2, adv_x
    real(sp) :: fl, f_frac, c_rgb(3), dither, r0, r1, r2, r3
    integer :: acc(3), acc_hi(3), glow_c(3), mid(3), bg_c(3), txt_hi(3)

    st = status_ok()
    if (nx < 2 .or. ny < 2 .or. out_w < 64 .or. out_h < 64 .or. &
        out_w > MAX_PNG_DIM .or. out_h > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_cinema_png: invalid dimensions (max 4096)')
      return
    end if
    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) dprof = display_profile
    end if
    allocate(opt_f(nx, ny))
    if (dprof /= DISPLAY_OLED) then
      allocate(opt_t(nx, ny))
      call display_apply_optics(dprof, lut%is_diverging, nx, ny, field, opt_f, opt_t)
      deallocate(opt_t)
    else
      opt_f = field
    end if

    allocate(img(3, out_w, out_h), ix_tab(out_w), iy_tab(out_h), tx_tab(out_w), dx2_tab(out_w))
    do x = 1, out_w
      fl = 1.0_sp + real(x - 1, sp) * real(nx - 1, sp) / real(out_w - 1, sp)
      ix_tab(x) = max(1, min(nx, int(fl)))
      tx_tab(x) = fl - real(ix_tab(x), sp)
      f_frac = (real(x, sp) / real(out_w, sp) - 0.5_sp) * 2.0_sp
      dx2_tab(x) = f_frac * f_frac * 0.65_sp
    end do

    ! Smooth 4-tap Catmull-Rom bicubic upsampling + linear-light LUT interpolation + IGN dither.
    do y = 1, out_h
      fy = 1.0_sp + real(y - 1, sp) * real(ny - 1, sp) / real(out_h - 1, sp)
      iy0  = max(1, min(ny, int(fy)))
      iym1 = max(1, iy0 - 1)
      iy1  = min(ny, iy0 + 1)
      iyp2 = min(ny, iy0 + 2)
      ty   = fy - real(iy0, sp)
      dy_n = (real(y, sp) / real(out_h, sp) - 0.5_sp) * 2.0_sp
      do x = 1, out_w
        ix0  = ix_tab(x)
        ixm1 = max(1, ix0 - 1)
        ix1  = min(nx, ix0 + 1)
        ixp2 = min(nx, ix0 + 2)
        r0 = catmull_rom_sp(opt_f(ixm1, iym1), opt_f(ix0, iym1), opt_f(ix1, iym1), opt_f(ixp2, iym1), tx_tab(x))
        r1 = catmull_rom_sp(opt_f(ixm1, iy0 ), opt_f(ix0, iy0 ), opt_f(ix1, iy0 ), opt_f(ixp2, iy0 ), tx_tab(x))
        r2 = catmull_rom_sp(opt_f(ixm1, iy1 ), opt_f(ix0, iy1 ), opt_f(ix1, iy1 ), opt_f(ixp2, iy1 ), tx_tab(x))
        r3 = catmull_rom_sp(opt_f(ixm1, iyp2), opt_f(ix0, iyp2), opt_f(ix1, iyp2), opt_f(ixp2, iyp2), tx_tab(x))
        val = max(0.0_sp, min(1.0_sp, catmull_rom_sp(r0, r1, r2, r3, ty)))
        call palette_sample_linear(lut, val, c_rgb)
        vig = max(0.80_sp, 1.0_sp - 0.12_sp * (dx2_tab(x) + dy_n * dy_n * 0.85_sp))
        dither = ign_dither(x, y) * 0.85_sp
        img(:, x, y) = max(0, min(255, nint(c_rgb * vig + dither)))
      end do
    end do
    deallocate(ix_tab, iy_tab, tx_tab, dx2_tab, opt_f)

    if (len_trim(title) > 0) then
      sc_txt = max(1.0_sp, real(out_h, sp) / 720.0_sp)
      acc    = lut%rgb(:, 225)
      acc_hi = lut%rgb(:, 248)
      glow_c = lut%rgb(:, 180)
      mid    = lut%rgb(:, 155)
      bg_c   = [10, 12, 18]
      txt_hi = [238, 241, 248]

      tw1 = measure_sdf_text(trim(title), 13.0_sp * sc_txt)
      tw2 = measure_sdf_text(trim(subtitle), 10.0_sp * sc_txt)
      bw  = max(tw1, tw2) + 46.0_sp * sc_txt
      bh  = merge(48.0_sp, 32.0_sp, len_trim(subtitle) > 0) * sc_txt
      pad_x = 22.0_sp * sc_txt
      pad_y = real(out_h, sp) - bh - 22.0_sp * sc_txt
      call draw_rrect_shadow(img, out_w, out_h, pad_x, pad_y + 4.0_sp * sc_txt, bw, bh, &
           9.0_sp * sc_txt, 14.0_sp * sc_txt, 0.45_sp)
      call draw_sdf_rrect(img, out_w, out_h, pad_x, pad_y, bw, bh, 9.0_sp * sc_txt, &
           bg_c, 0.84_sp, mid, 0.68_sp)
      call draw_glow_dot(img, out_w, out_h, pad_x + 16.0_sp * sc_txt, pad_y + 16.0_sp * sc_txt, &
           3.5_sp * sc_txt, 10.0_sp * sc_txt, acc_hi, glow_c)
      call draw_sdf_text(img, out_w, out_h, pad_x + 30.0_sp * sc_txt, pad_y + 10.0_sp * sc_txt, &
           13.0_sp * sc_txt, 0.088_sp, trim(title), txt_hi, adv_x)
      if (len_trim(subtitle) > 0) then
        call draw_sdf_text(img, out_w, out_h, pad_x + 30.0_sp * sc_txt, pad_y + 29.0_sp * sc_txt, &
             10.0_sp * sc_txt, 0.068_sp, trim(subtitle), acc, adv_x)
      end if
    end if

    call write_rgb_png(path, img, out_w, out_h, st)
    deallocate(img)
  end subroutine write_cinema_png

  !> Render a pure-Fortran SwirlMark Hardware Benchmark Scorecard PNG
  !> with luminous amber phosphor aesthetic and SDF geometric monospace typography.
  subroutine write_bench_card_png(path, hw_label, triad_gbs, score, verdict, ntiers, &
       tier_names, tier_nx, tier_ny, mac_mcups, mac_fps, lbm_mlups, lbm_fps, st, &
       target_label, cpu_score)
    character(len=*), intent(in) :: path, hw_label, verdict
    real(sp), intent(in) :: triad_gbs
    integer, intent(in) :: score, ntiers
    character(len=*), intent(in) :: tier_names(ntiers)
    integer, intent(in) :: tier_nx(ntiers), tier_ny(ntiers)
    real(sp), intent(in) :: mac_mcups(ntiers), mac_fps(ntiers), lbm_mlups(ntiers), lbm_fps(ntiers)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: target_label
    integer, intent(in), optional :: cpu_score
    integer, parameter :: IMG_W = 960, IMG_H = 560
    integer, allocatable :: img(:, :, :)
    integer :: x, y, k, n_show, ry
    real(sp) :: dx_n, dy_n, glow_bg, adv_x, tw, tw_t, bar_w, max_mcups, frac, rx_p
    integer :: bg0(3), card_c(3), acc(3), acc_hi(3), glow_c(3), mid(3), teal_c(3)
    integer :: txt_hi(3), txt_dim(3), txt_mute(3), div_c(3), dark_fg(3), track_c(3)
    character(len=40) :: s_score, s_triad, s_dim, s_mac, s_lbm, s_fps, s_tgt, s_cmp

    st = status_ok()
    if (ntiers < 1) then
      st = status_fail(STAT_INVALID_ARG, 'write_bench_card_png: need at least 1 tier')
      return
    end if

    bg0      = [  8,  10,  15]
    card_c   = [ 13,  16,  24]
    acc      = [246, 178,  66]
    acc_hi   = [255, 214, 130]
    glow_c   = [232, 134,  34]
    mid      = [194, 140,  72]
    txt_hi   = [238, 241, 248]
    txt_dim  = [152, 160, 178]
    txt_mute = [112, 120, 138]
    div_c    = [ 42,  47,  60]
    dark_fg  = [ 14,  12,  10]
    track_c  = [ 28,  32,  44]
    teal_c   = [ 92, 208, 196]

    allocate(img(3, IMG_W, IMG_H))
    ! Deep obsidian backdrop with warm amber radial horizon aura.
    do y = 1, IMG_H
      dy_n = (real(y, sp) / real(IMG_H, sp) - 0.18_sp)
      do x = 1, IMG_W
        dx_n = (real(x, sp) / real(IMG_W, sp) - 0.50_sp)
        glow_bg = exp(-4.8_sp * (dx_n * dx_n * 1.4_sp + dy_n * dy_n * 2.2_sp))
        img(1, x, y) = min(255, bg0(1) + nint(34.0_sp * glow_bg))
        img(2, x, y) = min(255, bg0(2) + nint(20.0_sp * glow_bg))
        img(3, x, y) = min(255, bg0(3) + nint( 8.0_sp * glow_bg))
      end do
    end do

    ! Outer precision frame card.
    call draw_sdf_rrect(img, IMG_W, IMG_H, 24.0_sp, 22.0_sp, real(IMG_W - 48, sp), &
         real(IMG_H - 44, sp), 14.0_sp, card_c, 0.90_sp, mid, 0.55_sp)

    ! Header banner (clip long compiler URLs cleanly so they never overlap the right-side score).
    call draw_glow_dot(img, IMG_W, IMG_H, 52.0_sp, 54.0_sp, 4.8_sp, 14.0_sp, acc_hi, glow_c)
    call draw_sdf_text(img, IMG_W, IMG_H, 70.0_sp, 46.0_sp, 16.0_sp, 0.090_sp, &
         'SWIRLMARK', acc_hi, adv_x)
    block
      character(len=64) :: hw_short
      integer :: paren_p
      hw_short = trim(adjustl(hw_label))
      paren_p = index(hw_short, '(http')
      if (paren_p > 4) hw_short = trim(hw_short(1:paren_p - 1))
      if (len_trim(hw_short) > 60) hw_short = hw_short(1:57) // '...'
      call draw_sdf_text(img, IMG_W, IMG_H, 70.0_sp, 70.0_sp, 10.6_sp, 0.068_sp, &
           trim(hw_short), txt_dim, adv_x)
    end block

    ! Right-side SwirlMark Score + Verdict badge.
    write(s_score, '(i0)') score
    tw = measure_sdf_text(trim(s_score), 28.0_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 46, sp) - tw, 38.0_sp, 28.0_sp, 0.092_sp, &
         trim(s_score), acc_hi, adv_x)
    tw = measure_sdf_text('SWIRLMARK SCORE', 9.2_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 46, sp) - tw, 72.0_sp, 9.2_sp, 0.068_sp, &
         'SWIRLMARK SCORE', txt_mute, adv_x)

    ! Verdict pill + Target badge + STREAM triad + optional GPU/CPU speedup pill.
    tw = measure_sdf_text(trim(verdict), 11.0_sp)
    call draw_sdf_rrect(img, IMG_W, IMG_H, 46.0_sp, 98.0_sp, tw + 24.0_sp, 26.0_sp, 7.0_sp, &
         acc, 0.96_sp, acc_hi, 0.50_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, 58.0_sp, 105.0_sp, 11.0_sp, 0.090_sp, &
         trim(verdict), dark_fg, adv_x)
    rx_p = 46.0_sp + tw + 36.0_sp

    s_tgt = ''
    if (present(target_label)) s_tgt = trim(target_label)
    if (len_trim(s_tgt) > 0) then
      tw_t = measure_sdf_text(trim(s_tgt), 10.2_sp)
      call draw_sdf_rrect(img, IMG_W, IMG_H, rx_p, 98.0_sp, tw_t + 20.0_sp, 26.0_sp, 7.0_sp, &
           [22, 34, 46], 0.94_sp, teal_c, 0.55_sp)
      call draw_sdf_text(img, IMG_W, IMG_H, rx_p + 10.0_sp, 105.0_sp, 10.2_sp, 0.082_sp, &
           trim(s_tgt), teal_c, adv_x)
      rx_p = rx_p + tw_t + 32.0_sp
    end if

    write(s_mac, '(f7.1)') triad_gbs
    s_triad = 'STREAM Triad: ' // trim(adjustl(s_mac)) // ' GB/s'
    call draw_sdf_text(img, IMG_W, IMG_H, rx_p, 105.0_sp, 11.0_sp, 0.072_sp, &
         trim(s_triad), mid, adv_x)
    rx_p = rx_p + adv_x + 22.0_sp
    if (present(cpu_score)) then
      if (cpu_score > 0) then
        write(s_lbm, '(f6.2)') real(score, sp) / real(cpu_score, sp)
        write(s_cmp, '(a,i0,a,a,a)') 'CPU ', cpu_score, ' (', trim(adjustl(s_lbm)), 'x)'
        call draw_sdf_text(img, IMG_W, IMG_H, rx_p, 105.0_sp, 10.6_sp, 0.076_sp, &
             trim(s_cmp), teal_c, adv_x)
      end if
    end if

    ! Table header divider & column labels.
    do x = 44, IMG_W - 44
      call blend_pixel(img, IMG_W, IMG_H, x, 140, div_c, 0.90_sp)
    end do
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'TIER', txt_mute, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 162.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'GRID', txt_mute, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 294.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'MAC MCUPS', txt_mute, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 424.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'LBM MLUPS', txt_mute, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 558.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'REALTIME FPS', txt_mute, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 718.0_sp, 152.0_sp, 10.0_sp, 0.072_sp, 'THROUGHPUT', txt_mute, adv_x)

    n_show = min(6, ntiers)
    max_mcups = 1.0_sp
    do k = 1, n_show
      max_mcups = max(max_mcups, max(mac_mcups(k), lbm_mlups(k)))
    end do

    do k = 1, n_show
      ry = 182 + (k - 1) * 52
      if (k == n_show) then
        call draw_sdf_rrect(img, IMG_W, IMG_H, 40.0_sp, real(ry - 8, sp), real(IMG_W - 80, sp), &
             40.0_sp, 8.0_sp, acc, 0.13_sp, acc, 0.45_sp)
      else
        call draw_sdf_rrect(img, IMG_W, IMG_H, 40.0_sp, real(ry - 8, sp), real(IMG_W - 80, sp), &
             40.0_sp, 8.0_sp, [20, 24, 34], 0.65_sp, div_c, 0.40_sp)
      end if

      call draw_sdf_text(img, IMG_W, IMG_H, 52.0_sp, real(ry + 5, sp), 12.0_sp, 0.086_sp, &
           trim(tier_names(k)), merge(acc_hi, txt_hi, k == n_show), adv_x)
      write(s_dim, '(i0,a,i0)') tier_nx(k), 'x', tier_ny(k)
      call draw_sdf_text(img, IMG_W, IMG_H, 162.0_sp, real(ry + 6, sp), 11.2_sp, 0.068_sp, &
           trim(s_dim), txt_dim, adv_x)
      write(s_mac, '(f8.1)') mac_mcups(k)
      call draw_sdf_text(img, IMG_W, IMG_H, 294.0_sp, real(ry + 6, sp), 11.5_sp, 0.076_sp, &
           trim(adjustl(s_mac)), acc, adv_x)
      write(s_lbm, '(f8.1)') lbm_mlups(k)
      call draw_sdf_text(img, IMG_W, IMG_H, 424.0_sp, real(ry + 6, sp), 11.5_sp, 0.076_sp, &
           trim(adjustl(s_lbm)), txt_hi, adv_x)
      write(s_fps, '(f7.1,a)') max(mac_fps(k), lbm_fps(k)), ' fps'
      call draw_sdf_text(img, IMG_W, IMG_H, 558.0_sp, real(ry + 6, sp), 11.5_sp, 0.084_sp, &
           trim(adjustl(s_fps)), merge(acc_hi, mid, max(mac_fps(k), lbm_fps(k)) >= 30.0_sp), adv_x)

      ! Dual-bar visual throughput meter.
      bar_w = 186.0_sp
      call draw_sdf_rrect(img, IMG_W, IMG_H, 718.0_sp, real(ry + 3, sp), bar_w, 7.0_sp, 3.5_sp, &
           track_c, 1.0_sp, track_c, 0.0_sp)
      frac = max(0.05_sp, min(1.0_sp, mac_mcups(k) / max_mcups))
      call draw_sdf_rrect(img, IMG_W, IMG_H, 718.0_sp, real(ry + 3, sp), bar_w * frac, 7.0_sp, 3.5_sp, &
           acc, 1.0_sp, acc_hi, 0.30_sp)

      call draw_sdf_rrect(img, IMG_W, IMG_H, 718.0_sp, real(ry + 15, sp), bar_w, 7.0_sp, 3.5_sp, &
           track_c, 1.0_sp, track_c, 0.0_sp)
      frac = max(0.05_sp, min(1.0_sp, lbm_mlups(k) / max_mcups))
      call draw_sdf_rrect(img, IMG_W, IMG_H, 718.0_sp, real(ry + 15, sp), bar_w * frac, 7.0_sp, 3.5_sp, &
           [116, 206, 172], 0.92_sp, [170, 236, 210], 0.25_sp)
    end do

    ! Footer legend.
    do x = 44, IMG_W - 44
      call blend_pixel(img, IMG_W, IMG_H, x, IMG_H - 54, div_c, 0.85_sp)
    end do
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp, real(IMG_H - 42, sp), 9.8_sp, 0.068_sp, &
         'MAC RB-SOR20 (amber) ~ LBM D2Q9+D2Q5 (teal) ~ Verified FP32/FP64 receipts', txt_dim, adv_x)
    tw = measure_sdf_text('swirltran swirlmark', 9.8_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 48, sp) - tw, real(IMG_H - 42, sp), &
         9.8_sp, 0.074_sp, 'swirltran swirlmark', mid, adv_x)

    call write_rgb_png(path, img, IMG_W, IMG_H, st)
    deallocate(img)
  end subroutine write_bench_card_png

  !> Render a pure-Fortran 2x2 Simultaneous 4-PDE Quad-Physics Command Wall PNG
  !> showcasing 4 live solvers in 4 independent OKLab phosphor palettes with SDF typography.
  subroutine write_quad_showcase_png(path, nx, ny, f1, f2, f3, f4, t1, t2, t3, t4, &
       lbl1, eq1, lbl2, eq2, lbl3, eq3, lbl4, eq4, footer_txt, st)
    character(len=*), intent(in) :: path, lbl1, eq1, lbl2, eq2, lbl3, eq3, lbl4, eq4, footer_txt
    integer, intent(in) :: nx, ny, t1, t2, t3, t4
    real(sp), intent(in) :: f1(nx, ny), f2(nx, ny), f3(nx, ny), f4(nx, ny)
    type(status_t), intent(out) :: st
    integer, parameter :: IMG_W = 1120, IMG_H = 688, PW = 528, PH = 276
    integer, allocatable :: img(:, :, :)
    integer :: x, y
    real(sp) :: dx_n, dy_n, glow_bg, adv_x, tw
    integer :: bg0(3), acc(3), acc_hi(3), glow_c(3), mid(3), txt_hi(3), txt_dim(3), div_c(3)

    st = status_ok()
    if (nx < 8 .or. ny < 8) then
      st = status_fail(STAT_INVALID_ARG, 'write_quad_showcase_png: grid too small')
      return
    end if

    bg0     = [  7,   9,  14]
    acc     = [246, 178,  66]
    acc_hi  = [255, 214, 130]
    glow_c  = [232, 134,  34]
    mid     = [194, 140,  72]
    txt_hi  = [238, 241, 248]
    txt_dim = [148, 156, 174]
    div_c   = [ 40,  45,  58]

    allocate(img(3, IMG_W, IMG_H))
    do y = 1, IMG_H
      dy_n = real(y, sp) / real(IMG_H, sp) - 0.10_sp
      do x = 1, IMG_W
        dx_n = real(x, sp) / real(IMG_W, sp) - 0.50_sp
        glow_bg = exp(-5.0_sp * (dx_n * dx_n * 1.4_sp + dy_n * dy_n * 3.0_sp))
        img(1, x, y) = min(255, bg0(1) + nint(28.0_sp * glow_bg))
        img(2, x, y) = min(255, bg0(2) + nint(17.0_sp * glow_bg))
        img(3, x, y) = min(255, bg0(3) + nint( 8.0_sp * glow_bg))
      end do
    end do

    ! Header bar.
    call draw_glow_dot(img, IMG_W, IMG_H, 32.0_sp, 35.0_sp, 4.4_sp, 13.0_sp, acc_hi, glow_c)
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp, 28.0_sp, 14.5_sp, 0.090_sp, 'swirltran', txt_hi, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp + adv_x + 10.0_sp, 28.0_sp, 14.5_sp, 0.070_sp, &
         'quad-physics command wall', acc, adv_x)

    tw = measure_sdf_text('4 LIVE PDEs ~ 4 OKLAB PALETTES ~ REAL-TIME TELEMETRY', 10.0_sp)
    call draw_sdf_rrect(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw - 22.0_sp, 22.0_sp, &
         tw + 22.0_sp, 24.0_sp, 6.0_sp, [18, 22, 32], 0.92_sp, mid, 0.55_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw - 11.0_sp, 29.0_sp, &
         10.0_sp, 0.072_sp, '4 LIVE PDEs ~ 4 OKLAB PALETTES ~ REAL-TIME TELEMETRY', acc_hi, adv_x)

    ! 4 simultaneously evolved PDE viewports in 2x2 rounded glass frames.
    call draw_quad_panel(img, IMG_W, IMG_H, 24,  66, PW, PH, f1, nx, ny, t1, lbl1, eq1, st)
    if (status_is_ok(st)) call draw_quad_panel(img, IMG_W, IMG_H, 568,  66, PW, PH, f2, nx, ny, t2, lbl2, eq2, st)
    if (status_is_ok(st)) call draw_quad_panel(img, IMG_W, IMG_H, 24, 358, PW, PH, f3, nx, ny, t3, lbl3, eq3, st)
    if (status_is_ok(st)) call draw_quad_panel(img, IMG_W, IMG_H, 568, 358, PW, PH, f4, nx, ny, t4, lbl4, eq4, st)
    if (.not. status_is_ok(st)) then
      deallocate(img); return
    end if

    ! Sleek bottom telemetry strip.
    do x = 24, IMG_W - 24
      call blend_pixel(img, IMG_W, IMG_H, x, IMG_H - 38, div_c, 0.85_sp)
    end do
    call draw_glow_dot(img, IMG_W, IMG_H, 32.0_sp, real(IMG_H - 19, sp), 3.4_sp, 9.0_sp, acc_hi, glow_c)
    call draw_sdf_text(img, IMG_W, IMG_H, 46.0_sp, real(IMG_H - 24, sp), 10.2_sp, 0.070_sp, &
         trim(footer_txt), txt_dim, adv_x)
    tw = measure_sdf_text('swirltran quad ~ swirltran swirlmark', 10.2_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw, real(IMG_H - 24, sp), &
         10.2_sp, 0.076_sp, 'swirltran quad ~ swirltran swirlmark', mid, adv_x)

    call write_rgb_png(path, img, IMG_W, IMG_H, st)
    deallocate(img)
  end subroutine write_quad_showcase_png

  !> Wave 45 Flagship 24-Bit Multi-Material 2x2 RGB Command Wall PNG (1120x688)
  !> compositing 4 live RGB physics viewports with rounded SDF glass frames and telemetry.
  subroutine write_quad_rgb_showcase_png(path, rgb1, w1, h1, rgb2, w2, h2, rgb3, w3, h3, &
       rgb4, w4, h4, lbl1, eq1, lbl2, eq2, lbl3, eq3, lbl4, eq4, footer_txt, st)
    character(len=*), intent(in) :: path, lbl1, eq1, lbl2, eq2, lbl3, eq3, lbl4, eq4, footer_txt
    integer, intent(in) :: w1, h1, w2, h2, w3, h3, w4, h4
    integer, intent(in) :: rgb1(3, w1, h1), rgb2(3, w2, h2), rgb3(3, w3, h3), rgb4(3, w4, h4)
    type(status_t), intent(out) :: st
    integer, parameter :: IMG_W = 1120, IMG_H = 688, PW = 528, PH = 276
    integer, allocatable :: img(:, :, :)
    integer :: x, y
    real(sp) :: dx_n, dy_n, glow_bg, adv_x, tw
    integer :: bg0(3), acc(3), acc_hi(3), glow_c(3), mid(3), txt_hi(3), txt_dim(3), div_c(3)

    st = status_ok()
    if (w1 < 8 .or. h1 < 8 .or. w2 < 8 .or. h2 < 8 .or. &
        w3 < 8 .or. h3 < 8 .or. w4 < 8 .or. h4 < 8) then
      st = status_fail(STAT_INVALID_ARG, 'write_quad_rgb_showcase_png: panel too small')
      return
    end if

    bg0     = [  7,   9,  14]
    acc     = [246, 178,  66]
    acc_hi  = [255, 214, 130]
    glow_c  = [232, 134,  34]
    mid     = [194, 140,  72]
    txt_hi  = [238, 241, 248]
    txt_dim = [148, 156, 174]
    div_c   = [ 40,  45,  58]

    allocate(img(3, IMG_W, IMG_H))
    do y = 1, IMG_H
      dy_n = real(y, sp) / real(IMG_H, sp) - 0.10_sp
      do x = 1, IMG_W
        dx_n = real(x, sp) / real(IMG_W, sp) - 0.50_sp
        glow_bg = exp(-5.0_sp * (dx_n * dx_n * 1.4_sp + dy_n * dy_n * 3.0_sp))
        img(1, x, y) = min(255, bg0(1) + nint(24.0_sp * glow_bg))
        img(2, x, y) = min(255, bg0(2) + nint(18.0_sp * glow_bg))
        img(3, x, y) = min(255, bg0(3) + nint(14.0_sp * glow_bg))
      end do
    end do

    ! Header bar.
    call draw_glow_dot(img, IMG_W, IMG_H, 32.0_sp, 35.0_sp, 4.4_sp, 13.0_sp, acc_hi, glow_c)
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp, 28.0_sp, 14.5_sp, 0.090_sp, 'swirltran', txt_hi, adv_x)
    call draw_sdf_text(img, IMG_W, IMG_H, 48.0_sp + adv_x + 10.0_sp, 28.0_sp, 14.5_sp, 0.070_sp, &
         'flagship 24-bit command wall', acc, adv_x)

    tw = measure_sdf_text('EARTH ~ 3D VORTEX ~ MACH-3 EULER ~ 2D MHD', 10.0_sp)
    call draw_sdf_rrect(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw - 22.0_sp, 22.0_sp, &
         tw + 22.0_sp, 24.0_sp, 6.0_sp, [18, 22, 32], 0.92_sp, mid, 0.55_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw - 11.0_sp, 29.0_sp, &
         10.0_sp, 0.072_sp, 'EARTH ~ 3D VORTEX ~ MACH-3 EULER ~ 2D MHD', acc_hi, adv_x)

    ! 4 simultaneously evolved 24-bit RGB engines in 2x2 rounded glass frames.
    call draw_quad_rgb_panel(img, IMG_W, IMG_H,  24,  66, PW, PH, rgb1, w1, h1, &
         [76, 178, 246], [164, 224, 255], [58, 126, 184], lbl1, eq1)
    call draw_quad_rgb_panel(img, IMG_W, IMG_H, 568,  66, PW, PH, rgb2, w2, h2, &
         [246, 178, 66], [255, 222, 138], [174, 124, 54], lbl2, eq2)
    call draw_quad_rgb_panel(img, IMG_W, IMG_H,  24, 358, PW, PH, rgb3, w3, h3, &
         [124, 218, 206], [198, 246, 240], [74, 146, 142], lbl3, eq3)
    call draw_quad_rgb_panel(img, IMG_W, IMG_H, 568, 358, PW, PH, rgb4, w4, h4, &
         [236, 114, 198], [255, 190, 232], [156, 78, 146], lbl4, eq4)

    ! Sleek bottom telemetry strip.
    do x = 24, IMG_W - 24
      call blend_pixel(img, IMG_W, IMG_H, x, IMG_H - 38, div_c, 0.85_sp)
    end do
    call draw_glow_dot(img, IMG_W, IMG_H, 32.0_sp, real(IMG_H - 19, sp), 3.4_sp, 9.0_sp, acc_hi, glow_c)
    call draw_sdf_text(img, IMG_W, IMG_H, 46.0_sp, real(IMG_H - 24, sp), 10.2_sp, 0.070_sp, &
         trim(footer_txt), txt_dim, adv_x)
    tw = measure_sdf_text('swirltran quad ~ swirltran studio', 10.2_sp)
    call draw_sdf_text(img, IMG_W, IMG_H, real(IMG_W - 24, sp) - tw, real(IMG_H - 24, sp), &
         10.2_sp, 0.076_sp, 'swirltran quad ~ swirltran studio', mid, adv_x)

    call write_rgb_png(path, img, IMG_W, IMG_H, st)
    deallocate(img)
  end subroutine write_quad_rgb_showcase_png

  !> Render a pure-Fortran Global Weather Earth Showcase PNG (supports HiDPI & 4K UHD)
  !> with a translucent obsidian SDF corner telemetry card and optional colorbar pill.
  subroutine write_earth_showcase_png(path, rgb_in, w, h, title, subtitle, footer_txt, st, &
       scale_lut, cbar_lo, cbar_hi, cbar_title)
    type(palette_lut_t), intent(in), optional :: scale_lut
    character(len=*), intent(in), optional :: cbar_lo, cbar_hi, cbar_title
    integer :: x, left, right, y, idx
    character(len=*), intent(in) :: path, title, subtitle, footer_txt
    integer, intent(in) :: w, h
    integer, intent(in) :: rgb_in(3, w, h)
    type(status_t), intent(out) :: st
    integer, allocatable :: img(:, :, :)
    real(sp) :: sc, pad, card_w, card_h, adv_x, tw, fs1, fs2, cb_w, cb_h, cb_x, cb_y, fs3
    integer :: acc_hi(3), glow_c(3), mid(3), txt_hi(3), txt_dim(3), card_c(3)
    logical :: has_cbar

    st = status_ok()
    if (w < 64 .or. h < 64 .or. w > MAX_PNG_DIM .or. h > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_earth_showcase_png: invalid dimensions')
      return
    end if

    allocate(img(3, w, h))
    img = rgb_in

    acc_hi  = [132, 226, 255]
    glow_c  = [ 56, 162, 242]
    mid     = [118, 158, 210]
    txt_hi  = [244, 248, 255]
    txt_dim = [174, 192, 218]
    card_c  = [ 10,  15,  26]

    sc = max(0.75_sp, real(h, sp) / 640.0_sp)
    pad = 22.0_sp * sc
    fs1 = 14.5_sp * sc
    fs2 = 10.0_sp * sc
    fs3 = 8.8_sp * sc
    tw = max(measure_sdf_text(trim(title), fs1), measure_sdf_text(trim(subtitle), fs2))
    card_w = min(real(w, sp) - 2.0_sp * pad, tw + 56.0_sp * sc)
    card_h = 56.0_sp * sc
    has_cbar = present(scale_lut) .and. present(cbar_lo) .and. present(cbar_hi)

    if (present(scale_lut) .and. (.not. has_cbar)) then
      card_w = max(card_w, min(360.0_sp * sc, real(w, sp) - 2.0_sp * pad))
      card_h = 72.0_sp * sc
    end if
    ! Modern frosted glass telemetry card with soft ambient shadow & cool hairline border.
    call draw_rrect_shadow(img, w, h, pad, pad + 5.0_sp * sc, card_w, card_h, &
         12.0_sp * sc, 18.0_sp * sc, 0.44_sp)
    call draw_sdf_rrect(img, w, h, pad, pad, card_w, card_h, 12.0_sp * sc, &
         card_c, 0.74_sp, mid, 0.44_sp)
    call draw_glow_dot(img, w, h, pad + 20.0_sp * sc, pad + 20.0_sp * sc, &
         3.8_sp * sc, 11.0_sp * sc, acc_hi, glow_c)
    call draw_sdf_text(img, w, h, pad + 34.0_sp * sc, pad + 12.0_sp * sc, fs1, 0.086_sp, &
         trim(title), txt_hi, adv_x)
    call draw_sdf_text(img, w, h, pad + 34.0_sp * sc, pad + 35.0_sp * sc, fs2, 0.068_sp, &
         trim(subtitle), txt_dim, adv_x)

    ! Minimal corner telemetry pill (only rendered when footer_txt is non-empty).
    if (len_trim(footer_txt) > 0) then
      tw = measure_sdf_text(trim(footer_txt), fs2)
      call draw_sdf_rrect(img, w, h, real(w, sp) - pad - tw - 24.0_sp * sc, &
           real(h, sp) - pad - 27.0_sp * sc, tw + 24.0_sp * sc, 27.0_sp * sc, &
           9.0_sp * sc, card_c, 0.68_sp, mid, 0.36_sp)
      call draw_sdf_text(img, w, h, real(w, sp) - pad - tw - 12.0_sp * sc, &
           real(h, sp) - pad - 18.0_sp * sc, fs2, 0.070_sp, trim(footer_txt), txt_dim, adv_x)
    end if

    if (has_cbar) then
      cb_w = min(244.0_sp * sc, 0.38_sp * real(w, sp))
      cb_h = 44.0_sp * sc
      cb_x = pad
      cb_y = real(h, sp) - pad - cb_h
      call draw_rrect_shadow(img, w, h, cb_x, cb_y + 3.0_sp * sc, cb_w, cb_h, &
           9.0_sp * sc, 12.0_sp * sc, 0.38_sp)
      call draw_sdf_rrect(img, w, h, cb_x, cb_y, cb_w, cb_h, 9.0_sp * sc, &
           card_c, 0.72_sp, mid, 0.38_sp)
      if (present(cbar_title)) then
        call draw_sdf_text(img, w, h, cb_x + 12.0_sp * sc, cb_y + 7.0_sp * sc, fs3, 0.072_sp, &
             trim(cbar_title), txt_hi, adv_x)
      end if
      left = max(1, nint(cb_x + 12.0_sp * sc))
      right = min(w, nint(cb_x + cb_w - 12.0_sp * sc))
      y = min(h, nint(cb_y + 20.0_sp * sc))
      do x = left, right
        idx = (x - left) * (LUT_SIZE - 1) / max(1, right - left)
        img(:, x, y:min(h, y + nint(6.0_sp * sc))) = spread(scale_lut%rgb(:, idx), 2, &
             min(h - y, nint(6.0_sp * sc)) + 1)
      end do
      call draw_sdf_text(img, w, h, cb_x + 12.0_sp * sc, cb_y + 30.0_sp * sc, fs3, 0.068_sp, &
           trim(cbar_lo), txt_dim, adv_x)
      tw = measure_sdf_text(trim(cbar_hi), fs3)
      call draw_sdf_text(img, w, h, cb_x + cb_w - 12.0_sp * sc - tw, cb_y + 30.0_sp * sc, fs3, 0.068_sp, &
           trim(cbar_hi), txt_dim, adv_x)
    else if (present(scale_lut)) then
      left = max(1, nint(pad + 34.0_sp * sc))
      right = min(w, nint(pad + card_w - 22.0_sp * sc))
      y = min(h, nint(pad + 55.0_sp * sc))
      do x = left, right
        idx = (x - left) * (LUT_SIZE - 1) / max(1, right - left)
        img(:, x, y:min(h, y + nint(5.0_sp * sc))) = spread(scale_lut%rgb(:, idx), 2, &
             min(h - y, nint(5.0_sp * sc)) + 1)
      end do
    end if
    call write_rgb_png(path, img, w, h, st, trim(title) // ' | ' // trim(subtitle) // ' | ' // trim(footer_txt))
    deallocate(img)
  end subroutine write_earth_showcase_png

  !> Composite a whisper-quiet frosted-glass museum plaque onto RGB(3, w, h) in the
  !> bottom-left corner with smooth opacity alpha in [0, 1] (for vibe/screensaver intros).
  subroutine png_overlay_vibe_plaque(rgb, w, h, title, subtitle, alpha)
    integer, intent(in) :: w, h
    integer, intent(inout) :: rgb(3, w, h)
    character(len=*), intent(in) :: title, subtitle
    real(sp), intent(in) :: alpha
    real(sp) :: a, sc, pad, fs1, fs2, tw, card_w, card_h, x0, y0, adv_x
    integer :: x1, x2, y1, y2, ix, iy, c
    integer :: acc_hi(3), glow_c(3), mid(3), txt_hi(3), txt_dim(3), card_c(3)
    integer, allocatable :: patch(:, :, :)

    if (w < 160 .or. h < 96) return
    if (alpha /= alpha) return
    a = max(0.0_sp, min(1.0_sp, alpha))
    if (a <= 0.01_sp) return

    sc = max(0.62_sp, min(1.35_sp, real(h, sp) / 720.0_sp))
    pad = 20.0_sp * sc
    fs1 = 13.0_sp * sc
    fs2 = 9.0_sp * sc
    tw = max(measure_sdf_text(trim(title), fs1), measure_sdf_text(trim(subtitle), fs2))
    card_w = min(real(w, sp) - 2.0_sp * pad, tw + 50.0_sp * sc)
    card_h = 50.0_sp * sc
    x0 = pad
    y0 = real(h, sp) - pad - card_h

    x1 = max(1, floor(x0 - 16.0_sp * sc))
    y1 = max(1, floor(y0 - 12.0_sp * sc))
    x2 = min(w, ceiling(x0 + card_w + 16.0_sp * sc))
    y2 = min(h, ceiling(y0 + card_h + 16.0_sp * sc))
    if (x2 <= x1 + 8 .or. y2 <= y1 + 8) return

    acc_hi  = [148, 232, 255]
    glow_c  = [ 62, 168, 244]
    mid     = [122, 166, 218]
    txt_hi  = [244, 248, 255]
    txt_dim = [178, 198, 224]
    card_c  = [  8,  12,  22]

    allocate(patch(3, x2 - x1 + 1, y2 - y1 + 1))
    patch = rgb(:, x1:x2, y1:y2)
    call draw_rrect_shadow(patch, x2 - x1 + 1, y2 - y1 + 1, &
         x0 - real(x1 - 1, sp), y0 - real(y1 - 1, sp) + 4.0_sp * sc, card_w, card_h, &
         11.0_sp * sc, 14.0_sp * sc, 0.42_sp)
    call draw_sdf_rrect(patch, x2 - x1 + 1, y2 - y1 + 1, &
         x0 - real(x1 - 1, sp), y0 - real(y1 - 1, sp), card_w, card_h, &
         11.0_sp * sc, card_c, 0.72_sp, mid, 0.40_sp)
    call draw_glow_dot(patch, x2 - x1 + 1, y2 - y1 + 1, &
         x0 - real(x1 - 1, sp) + 18.0_sp * sc, y0 - real(y1 - 1, sp) + 18.0_sp * sc, &
         3.4_sp * sc, 9.5_sp * sc, acc_hi, glow_c)
    call draw_sdf_text(patch, x2 - x1 + 1, y2 - y1 + 1, &
         x0 - real(x1 - 1, sp) + 32.0_sp * sc, y0 - real(y1 - 1, sp) + 10.0_sp * sc, &
         fs1, 0.084_sp, trim(title), txt_hi, adv_x)
    call draw_sdf_text(patch, x2 - x1 + 1, y2 - y1 + 1, &
         x0 - real(x1 - 1, sp) + 32.0_sp * sc, y0 - real(y1 - 1, sp) + 31.0_sp * sc, &
         fs2, 0.068_sp, trim(subtitle), txt_dim, adv_x)

    if (a >= 0.995_sp) then
      rgb(:, x1:x2, y1:y2) = patch
    else
      do concurrent (iy = y1:y2, ix = x1:x2) local(c)
        do c = 1, 3
          rgb(c, ix, iy) = max(0, min(255, nint( &
               (1.0_sp - a) * real(rgb(c, ix, iy), sp) + &
               a * real(patch(c, ix - x1 + 1, iy - y1 + 1), sp))))
        end do
      end do
    end if
    deallocate(patch)
  end subroutine png_overlay_vibe_plaque

  subroutine draw_quad_panel(img, img_w, img_h, x0, y0, pw, ph, fld, nx, ny, theme_id, lbl, eq, st)
    integer, intent(in) :: img_w, img_h, x0, y0, pw, ph, nx, ny, theme_id
    integer, intent(inout) :: img(3, img_w, img_h)
    real(sp), intent(in) :: fld(nx, ny)
    character(len=*), intent(in) :: lbl, eq
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: lut
    integer :: lx, ly, px, py, ix0, iy0, ix1, iy1, idx, rgb(3), acc(3), acc_hi(3), bd_c(3)
    real(sp) :: fx, fy, tx, ty, val, d, cov_in, cov_bd, dx_n, dy_n, vig, tw, adv_x

    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    acc    = lut%rgb(:, 215)
    acc_hi = lut%rgb(:, 248)
    bd_c   = lut%rgb(:, 135)

    do ly = 0, ph - 1
      py = y0 + ly
      fy = 1.0_sp + real(ly, sp) * real(ny - 1, sp) / real(ph - 1, sp)
      iy0 = max(1, min(ny, int(fy)))
      iy1 = min(ny, iy0 + 1)
      ty = fy - real(iy0, sp)
      dy_n = (real(ly, sp) / real(ph, sp) - 0.5_sp) * 2.0_sp
      do lx = 0, pw - 1
        px = x0 + lx
        d = sdf_rrect(real(px, sp), real(py, sp), real(x0, sp), real(y0, sp), &
                      real(pw, sp), real(ph, sp), 10.0_sp)
        cov_in = max(0.0_sp, min(1.0_sp, 0.5_sp - d))
        if (cov_in > 0.001_sp) then
          fx = 1.0_sp + real(lx, sp) * real(nx - 1, sp) / real(pw - 1, sp)
          ix0 = max(1, min(nx, int(fx)))
          ix1 = min(nx, ix0 + 1)
          tx = fx - real(ix0, sp)
          val = (1.0_sp - tx) * (1.0_sp - ty) * fld(ix0, iy0) + &
                tx            * (1.0_sp - ty) * fld(ix1, iy0) + &
                (1.0_sp - tx) * ty            * fld(ix0, iy1) + &
                tx            * ty            * fld(ix1, iy1)
          idx = quantize_level(val)
          rgb = lut%rgb(:, idx)
          dx_n = (real(lx, sp) / real(pw, sp) - 0.5_sp) * 2.0_sp
          vig = max(0.82_sp, 1.0_sp - 0.14_sp * (dx_n * dx_n * 0.65_sp + dy_n * dy_n * 0.85_sp))
          rgb = max(0, min(255, nint(real(rgb, sp) * vig)))
          call blend_pixel(img, img_w, img_h, px, py, rgb, cov_in)
        end if
        cov_bd = max(0.0_sp, min(1.0_sp, 1.15_sp - abs(d + 0.4_sp)))
        if (cov_bd > 0.001_sp) then
          call blend_pixel(img, img_w, img_h, px, py, bd_c, cov_bd * 0.80_sp)
        end if
      end do
    end do

    ! Top-left frosted title pill.
    tw = measure_sdf_text(trim(lbl), 11.0_sp)
    call draw_sdf_rrect(img, img_w, img_h, real(x0 + 12, sp), real(y0 + 12, sp), &
         tw + 32.0_sp, 24.0_sp, 6.0_sp, [9, 11, 17], 0.84_sp, bd_c, 0.65_sp)
    call draw_glow_dot(img, img_w, img_h, real(x0 + 23, sp), real(y0 + 24, sp), &
         3.2_sp, 8.5_sp, acc_hi, acc)
    call draw_sdf_text(img, img_w, img_h, real(x0 + 34, sp), real(y0 + 18, sp), &
         11.0_sp, 0.084_sp, trim(lbl), [240, 243, 250], adv_x)

    ! Bottom-right frosted PDE equation pill.
    if (len_trim(eq) > 0) then
      tw = measure_sdf_text(trim(eq), 9.6_sp)
      call draw_sdf_rrect(img, img_w, img_h, real(x0 + pw - 12, sp) - tw - 16.0_sp, &
           real(y0 + ph - 32, sp), tw + 16.0_sp, 20.0_sp, 5.0_sp, [9, 11, 17], 0.80_sp, bd_c, 0.45_sp)
      call draw_sdf_text(img, img_w, img_h, real(x0 + pw - 12, sp) - tw - 8.0_sp, &
           real(y0 + ph - 27, sp), 9.6_sp, 0.068_sp, trim(eq), acc_hi, adv_x)
    end if
  end subroutine draw_quad_panel

  subroutine draw_quad_rgb_panel(img, img_w, img_h, x0, y0, pw, ph, src_rgb, sw, sh, &
       acc, acc_hi, bd_c, lbl, eq)
    integer, intent(in) :: img_w, img_h, x0, y0, pw, ph, sw, sh
    integer, intent(inout) :: img(3, img_w, img_h)
    integer, intent(in) :: src_rgb(3, sw, sh), acc(3), acc_hi(3), bd_c(3)
    character(len=*), intent(in) :: lbl, eq
    integer :: lx, ly, px, py, ix0, iy0, ix1, iy1, rgb(3), c
    real(sp) :: fx, fy, tx, ty, v00, v10, v01, v11, d, cov_in, cov_bd, tw, adv_x

    do ly = 0, ph - 1
      py = y0 + ly
      fy = 1.0_sp + real(ly, sp) * real(sh - 1, sp) / real(max(1, ph - 1), sp)
      iy0 = max(1, min(sh, int(fy)))
      iy1 = min(sh, iy0 + 1)
      ty = fy - real(iy0, sp)
      do lx = 0, pw - 1
        px = x0 + lx
        d = sdf_rrect(real(px, sp), real(py, sp), real(x0, sp), real(y0, sp), &
                      real(pw, sp), real(ph, sp), 10.0_sp)
        cov_in = max(0.0_sp, min(1.0_sp, 0.5_sp - d))
        if (cov_in > 0.001_sp) then
          if (sw == pw .and. sh == ph) then
            rgb = src_rgb(:, lx + 1, ly + 1)
          else
            fx = 1.0_sp + real(lx, sp) * real(sw - 1, sp) / real(max(1, pw - 1), sp)
            ix0 = max(1, min(sw, int(fx)))
            ix1 = min(sw, ix0 + 1)
            tx = fx - real(ix0, sp)
            do c = 1, 3
              v00 = real(src_rgb(c, ix0, iy0), sp); v10 = real(src_rgb(c, ix1, iy0), sp)
              v01 = real(src_rgb(c, ix0, iy1), sp); v11 = real(src_rgb(c, ix1, iy1), sp)
              rgb(c) = max(0, min(255, nint((1.0_sp - tx) * (1.0_sp - ty) * v00 + &
                   tx * (1.0_sp - ty) * v10 + (1.0_sp - tx) * ty * v01 + tx * ty * v11)))
            end do
          end if
          call blend_pixel(img, img_w, img_h, px, py, rgb, cov_in)
        end if
        cov_bd = max(0.0_sp, min(1.0_sp, 1.15_sp - abs(d + 0.4_sp)))
        if (cov_bd > 0.001_sp) then
          call blend_pixel(img, img_w, img_h, px, py, bd_c, cov_bd * 0.82_sp)
        end if
      end do
    end do

    ! Top-left frosted title pill.
    tw = measure_sdf_text(trim(lbl), 11.0_sp)
    call draw_sdf_rrect(img, img_w, img_h, real(x0 + 12, sp), real(y0 + 12, sp), &
         tw + 32.0_sp, 24.0_sp, 6.0_sp, [9, 11, 17], 0.84_sp, bd_c, 0.65_sp)
    call draw_glow_dot(img, img_w, img_h, real(x0 + 23, sp), real(y0 + 24, sp), &
         3.2_sp, 8.5_sp, acc_hi, acc)
    call draw_sdf_text(img, img_w, img_h, real(x0 + 34, sp), real(y0 + 18, sp), &
         11.0_sp, 0.084_sp, trim(lbl), [240, 243, 250], adv_x)

    ! Bottom-right frosted PDE equation pill.
    if (len_trim(eq) > 0) then
      tw = measure_sdf_text(trim(eq), 9.6_sp)
      call draw_sdf_rrect(img, img_w, img_h, real(x0 + pw - 12, sp) - tw - 16.0_sp, &
           real(y0 + ph - 32, sp), tw + 16.0_sp, 20.0_sp, 5.0_sp, [9, 11, 17], 0.80_sp, bd_c, 0.45_sp)
      call draw_sdf_text(img, img_w, img_h, real(x0 + pw - 12, sp) - tw - 8.0_sp, &
           real(y0 + ph - 27, sp), 9.6_sp, 0.068_sp, trim(eq), acc_hi, adv_x)
    end if
  end subroutine draw_quad_rgb_panel

  pure real(sp) function catmull_rom_sp(p0, p1, p2, p3, t) result(v)
    real(sp), intent(in) :: p0, p1, p2, p3, t
    real(sp) :: t2, t3
    t2 = t * t
    t3 = t2 * t
    v = 0.5_sp * ((2.0_sp * p1) + (-p0 + p2) * t + &
        (2.0_sp * p0 - 5.0_sp * p1 + 4.0_sp * p2 - p3) * t2 + &
        (-p0 + 3.0_sp * p1 - 3.0_sp * p2 + p3) * t3)
  end function catmull_rom_sp

  !> Gamma-2.0 linear-light pixel blend so luminous phosphor SDF strokes stay crisp.
  pure subroutine blend_pixel(img, w, h, x, y, col, alpha)
    integer, intent(in) :: w, h, x, y, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: alpha
    real(sp) :: a, inv_a, c_lin(3), b_lin(3)
    if (x < 1 .or. x > w .or. y < 1 .or. y > h) return
    if (alpha <= 0.001_sp) return
    a = min(1.0_sp, alpha)
    if (a >= 0.999_sp) then
      img(:, x, y) = max(0, min(255, col))
    else
      inv_a = 1.0_sp - a
      c_lin = real(max(0, min(255, col)), sp)
      b_lin = real(max(0, min(255, img(:, x, y))), sp)
      img(:, x, y) = max(0, min(255, nint(sqrt(a * c_lin * c_lin + inv_a * b_lin * b_lin))))
    end if
  end subroutine blend_pixel

  !> Separable 1D horizontal + vertical box blur for smooth frosted-glass backdrop.
  subroutine box_blur_rgb(buf, w, h, rad)
    integer, intent(in) :: w, h, rad
    integer, intent(inout) :: buf(3, w, h)
    integer, allocatable :: tmp(:, :, :)
    integer :: x, y, k, acc(3), cnt, x_add, x_sub, y_add, y_sub

    allocate(tmp(3, w, h))
    cnt = 2 * rad + 1
    do y = 1, h
      acc = 0
      do k = -rad, rad
        acc = acc + buf(:, max(1, min(w, 1 + k)), y)
      end do
      tmp(:, 1, y) = acc / cnt
      do x = 2, w
        x_add = min(w, x + rad)
        x_sub = max(1, x - rad - 1)
        acc = acc + buf(:, x_add, y) - buf(:, x_sub, y)
        tmp(:, x, y) = acc / cnt
      end do
    end do
    do x = 1, w
      acc = 0
      do k = -rad, rad
        acc = acc + tmp(:, x, max(1, min(h, 1 + k)))
      end do
      buf(:, x, 1) = acc / cnt
      do y = 2, h
        y_add = min(h, y + rad)
        y_sub = max(1, y - rad - 1)
        acc = acc + tmp(:, x, y_add) - tmp(:, x, y_sub)
        buf(:, x, y) = acc / cnt
      end do
    end do
    deallocate(tmp)
  end subroutine box_blur_rgb

  !> Signed distance to an axis-aligned rounded rectangle (negative inside, positive outside).
  pure function sdf_rrect(px, py, x0, y0, bw, bh, rad) result(d)
    real(sp), intent(in) :: px, py, x0, y0, bw, bh, rad
    real(sp) :: d, cx, cy, qx, qy, hx, hy
    cx = x0 + 0.5_sp * bw
    cy = y0 + 0.5_sp * bh
    hx = max(0.0_sp, 0.5_sp * bw - rad)
    hy = max(0.0_sp, 0.5_sp * bh - rad)
    qx = abs(px - cx) - hx
    qy = abs(py - cy) - hy
    d = hypot(max(qx, 0.0_sp), max(qy, 0.0_sp)) + min(max(qx, qy), 0.0_sp) - rad
  end function sdf_rrect

  pure subroutine draw_rrect_shadow(img, w, h, x0, y0, bw, bh, rad, spread, max_alpha)
    integer, intent(in) :: w, h
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: x0, y0, bw, bh, rad, spread, max_alpha
    integer :: x, y, xmin, xmax, ymin, ymax
    real(sp) :: d, t, a
    xmin = max(1, int(x0 - spread) - 2)
    xmax = min(w, int(x0 + bw + spread) + 2)
    ymin = max(1, int(y0 - spread) - 2)
    ymax = min(h, int(y0 + bh + spread) + 2)
    do y = ymin, ymax
      do x = xmin, xmax
        d = sdf_rrect(real(x, sp), real(y, sp), x0, y0, bw, bh, rad)
        if (d < spread) then
          if (d <= 0.0_sp) then
            a = max_alpha
          else
            t = 1.0_sp - d / spread
            a = max_alpha * t * t * (3.0_sp - 2.0_sp * t)
          end if
          call blend_pixel(img, w, h, x, y, [0, 0, 0], a)
        end if
      end do
    end do
  end subroutine draw_rrect_shadow

  pure subroutine draw_frosted_panel(img, w, h, blur_bg, cx0, cy0, cw, ch, rad, glass_c, bd_c, acc_c)
    integer, intent(in) :: w, h, cx0, cy0, cw, ch
    integer, intent(inout) :: img(3, w, h)
    integer, intent(in) :: blur_bg(3, cw, ch), glass_c(3), bd_c(3), acc_c(3)
    real(sp), intent(in) :: rad
    integer :: x, y, lx, ly, fill_c(3), top_sheen(3)
    real(sp) :: d, cov_in, cov_bd, grad_t, sheen_a

    do ly = 1, ch
      y = cy0 + ly - 1
      grad_t = max(0.0_sp, 1.0_sp - real(ly - 1, sp) / real(max(1, ch - 1), sp))
      do lx = 1, cw
        x = cx0 + lx - 1
        d = sdf_rrect(real(x, sp), real(y, sp), real(cx0, sp), real(cy0, sp), &
                      real(cw, sp), real(ch, sp), rad)
        cov_in = max(0.0_sp, min(1.0_sp, 0.5_sp - d))
        if (cov_in > 0.001_sp) then
          ! 22% blurred live fluid + 78% obsidian glass + subtle warm top sheen.
          fill_c = nint(0.22_sp * real(blur_bg(:, lx, ly), sp) + 0.78_sp * real(glass_c, sp) + &
                        grad_t * grad_t * real([10, 8, 5], sp))
          call blend_pixel(img, w, h, x, y, fill_c, cov_in * 0.96_sp)
          ! Subtle inner top-edge glass specular highlight.
          if (ly <= 2 .and. d < -0.5_sp) then
            sheen_a = 0.22_sp * real(3 - ly, sp) * 0.5_sp
            top_sheen = nint(0.55_sp * real(acc_c, sp) + 0.45_sp * real([255, 250, 240], sp))
            call blend_pixel(img, w, h, x, y, top_sheen, sheen_a * cov_in)
          end if
        end if
        ! Crisp anti-aliased 1.2px warm phosphor border.
        cov_bd = max(0.0_sp, min(1.0_sp, 1.15_sp - abs(d + 0.45_sp)))
        if (cov_bd > 0.001_sp) then
          call blend_pixel(img, w, h, x, y, bd_c, cov_bd * (0.68_sp + 0.24_sp * grad_t))
        end if
      end do
    end do
  end subroutine draw_frosted_panel

  pure subroutine draw_sdf_rrect(img, w, h, x0, y0, bw, bh, rad, fill_c, fill_a, bd_c, bd_a)
    integer, intent(in) :: w, h, fill_c(3), bd_c(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: x0, y0, bw, bh, rad, fill_a, bd_a
    integer :: x, y, xmin, xmax, ymin, ymax
    real(sp) :: d, cov_in, cov_bd

    xmin = max(1, int(x0) - 2)
    xmax = min(w, int(x0 + bw) + 2)
    ymin = max(1, int(y0) - 2)
    ymax = min(h, int(y0 + bh) + 2)
    do y = ymin, ymax
      do x = xmin, xmax
        d = sdf_rrect(real(x, sp), real(y, sp), x0, y0, bw, bh, rad)
        if (fill_a > 0.001_sp) then
          cov_in = max(0.0_sp, min(1.0_sp, 0.5_sp - d))
          if (cov_in > 0.001_sp) call blend_pixel(img, w, h, x, y, fill_c, cov_in * fill_a)
        end if
        if (bd_a > 0.001_sp) then
          cov_bd = max(0.0_sp, min(1.0_sp, 1.05_sp - abs(d + 0.35_sp)))
          if (cov_bd > 0.001_sp) call blend_pixel(img, w, h, x, y, bd_c, cov_bd * bd_a)
        end if
      end do
    end do
  end subroutine draw_sdf_rrect

  pure subroutine draw_glow_dot(img, w, h, cx, cy, rad, glow_r, core_c, halo_c)
    integer, intent(in) :: w, h, core_c(3), halo_c(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: cx, cy, rad, glow_r
    integer :: x, y, xmin, xmax, ymin, ymax
    real(sp) :: d, t, cov

    xmin = max(1, int(cx - glow_r) - 1)
    xmax = min(w, int(cx + glow_r) + 1)
    ymin = max(1, int(cy - glow_r) - 1)
    ymax = min(h, int(cy + glow_r) + 1)
    do y = ymin, ymax
      do x = xmin, xmax
        d = hypot(real(x, sp) - cx, real(y, sp) - cy)
        if (d < glow_r) then
          t = 1.0_sp - d / glow_r
          call blend_pixel(img, w, h, x, y, halo_c, 0.36_sp * t * t)
        end if
        cov = max(0.0_sp, min(1.0_sp, rad + 0.5_sp - d))
        if (cov > 0.001_sp) call blend_pixel(img, w, h, x, y, core_c, cov)
      end do
    end do
  end subroutine draw_glow_dot

  !> Anti-aliased SDF line segment with optional dashed period (dash_px <= 0 for solid).
  pure subroutine draw_sdf_line(img, w, h, x1, y1, x2, y2, half_w, col, alpha, dash_px)
    integer, intent(in) :: w, h, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: x1, y1, x2, y2, half_w, alpha
    real(sp), intent(in), optional :: dash_px
    integer :: x, y, xmin, xmax, ymin, ymax
    real(sp) :: d, cov, pad, vx, vy, vlen, dp_val, proj, ph

    if (alpha <= 0.001_sp) return
    pad = max(1.0_sp, half_w) + 2.0_sp
    xmin = max(1, int(min(x1, x2) - pad))
    xmax = min(w, int(max(x1, x2) + pad) + 1)
    ymin = max(1, int(min(y1, y2) - pad))
    ymax = min(h, int(max(y1, y2) + pad) + 1)
    dp_val = 0.0_sp
    if (present(dash_px)) dp_val = dash_px
    vx = x2 - x1; vy = y2 - y1
    vlen = max(1.0e-6_sp, hypot(vx, vy))
    do y = ymin, ymax
      do x = xmin, xmax
        d = d_seg(real(x, sp), real(y, sp), x1, y1, x2, y2)
        cov = max(0.0_sp, min(1.0_sp, half_w + 0.65_sp - d))
        if (cov > 0.002_sp) then
          if (dp_val > 1.0_sp) then
            proj = ((real(x, sp) - x1) * vx + (real(y, sp) - y1) * vy) / vlen
            ph = modulo(proj, 2.0_sp * dp_val)
            if (ph > dp_val) cycle
          end if
          call blend_pixel(img, w, h, x, y, col, cov * alpha)
        end if
      end do
    end do
  end subroutine draw_sdf_line

  pure function measure_sdf_text(txt, gh) result(w)
    character(len=*), intent(in) :: txt
    real(sp), intent(in) :: gh
    real(sp) :: w
    integer :: n
    n = len(txt)
    if (n <= 0) then
      w = 0.0_sp
    else
      w = real(n - 1, sp) * 0.76_sp * gh + 0.68_sp * gh
    end if
  end function measure_sdf_text

  pure function measure_keycap_hint(key_txt, lbl_txt, gh) result(total_w)
    character(len=*), intent(in) :: key_txt, lbl_txt
    real(sp), intent(in) :: gh
    real(sp) :: total_w, kw, lw
    kw = measure_sdf_text(key_txt, gh) + 12.0_sp
    lw = measure_sdf_text(lbl_txt, gh)
    total_w = kw + 6.0_sp + lw
  end function measure_keycap_hint

  pure subroutine draw_keycap_hint(img, w, h, x_cur, y_top, key_txt, lbl_txt, gh, &
                                   kbg, kbd, kfg, lfg)
    integer, intent(in) :: w, h, kbg(3), kbd(3), kfg(3), lfg(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(inout) :: x_cur
    real(sp), intent(in) :: y_top, gh
    character(len=*), intent(in) :: key_txt, lbl_txt
    real(sp) :: kw, pill_w, adv_x, bh

    kw = measure_sdf_text(key_txt, gh)
    pill_w = kw + 12.0_sp
    bh = gh + 9.0_sp
    call draw_sdf_rrect(img, w, h, x_cur, y_top, pill_w, bh, 4.5_sp, kbg, 0.96_sp, kbd, 0.85_sp)
    call draw_sdf_text(img, w, h, x_cur + 6.0_sp, y_top + 4.5_sp, gh, 0.074_sp, key_txt, kfg, adv_x)
    call draw_sdf_text(img, w, h, x_cur + pill_w + 6.0_sp, y_top + 4.5_sp, gh, 0.068_sp, lbl_txt, lfg, adv_x)
    x_cur = x_cur + pill_w + 6.0_sp + measure_sdf_text(lbl_txt, gh)
  end subroutine draw_keycap_hint

  !> Anti-aliased SDF geometric monospace string renderer (isotropic subpixel distance).
  pure subroutine draw_sdf_text(img, w, h, x0, y0, gh, weight, txt, col, width_out)
    integer, intent(in) :: w, h, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: x0, y0, gh, weight
    character(len=*), intent(in) :: txt
    real(sp), intent(out) :: width_out
    integer :: i, x, y, xmin, xmax, ymin, ymax
    real(sp) :: gx, sr_px, aa, px, py, d_px, cov
    character(len=1) :: ch

    sr_px = weight * gh
    aa = 0.55_sp
    do i = 1, len(txt)
      ch = txt(i:i)
      if (ch == ' ') cycle
      gx = x0 + real(i - 1, sp) * 0.76_sp * gh
      xmin = max(1, int(gx - 0.12_sp * gh) - 2)
      xmax = min(w, int(gx + 0.82_sp * gh) + 2)
      ymin = max(1, int(y0 - 0.14_sp * gh) - 2)
      ymax = min(h, int(y0 + 1.38_sp * gh) + 2)
      do y = ymin, ymax
        py = (real(y, sp) - y0) / gh
        do x = xmin, xmax
          px = (real(x, sp) - gx) / gh
          d_px = sdf_glyph(ch, px, py) * gh
          cov = max(0.0_sp, min(1.0_sp, (sr_px + aa - d_px) / (2.0_sp * aa)))
          if (cov > 0.002_sp) then
            call blend_pixel(img, w, h, x, y, col, cov)
          end if
        end do
      end do
    end do
    width_out = measure_sdf_text(txt, gh)
  end subroutine draw_sdf_text

  pure function d_seg(px, py, x1, y1, x2, y2) result(d)
    real(sp), intent(in) :: px, py, x1, y1, x2, y2
    real(sp) :: d, vx, vy, wx, wy, denom, t
    vx = x2 - x1
    vy = y2 - y1
    wx = px - x1
    wy = py - y1
    denom = vx * vx + vy * vy
    if (denom <= 1.0e-12_sp) then
      d = hypot(wx, wy)
    else
      t = max(0.0_sp, min(1.0_sp, (wx * vx + wy * vy) / denom))
      d = hypot(wx - t * vx, wy - t * vy)
    end if
  end function d_seg

  pure function d_pt(px, py, cx, cy) result(d)
    real(sp), intent(in) :: px, py, cx, cy
    real(sp) :: d
    d = hypot(px - cx, py - cy)
  end function d_pt

  pure function d_carc(px, py, cx, cy, r, a1, a2) result(d)
    real(sp), intent(in) :: px, py, cx, cy, r, a1, a2
    real(sp) :: d, dx, dy, ang, da, span, d1, d2
    real(sp), parameter :: TWO_PI = 6.283185307179586_sp

    dx = px - cx
    dy = py - cy
    if (dx == 0.0_sp .and. dy == 0.0_sp) then
      d = abs(r)
      return
    end if
    span = a2 - a1
    ang = atan2(dy, dx)
    da = modulo(ang - a1, TWO_PI)
    if (da <= span) then
      d = abs(hypot(dx, dy) - r)
    else
      d1 = hypot(px - (cx + r * cos(a1)), py - (cy + r * sin(a1)))
      d2 = hypot(px - (cx + r * cos(a2)), py - (cy + r * sin(a2)))
      d = min(d1, d2)
    end if
  end function d_carc

  !> Exact isotropic signed-distance geometric monospace glyph library (A-Z, a-z, 0-9, icons).
  !> Coordinate space: x in [0.08, 0.64] (center 0.36), y=0 cap-top, y=0.32 x-height, y=1 baseline.
  pure function sdf_glyph(ch, x, y) result(d)
    character(len=1), intent(in) :: ch
    real(sp), intent(in) :: x, y
    real(sp) :: d
    real(sp), parameter :: PI = 3.141592653589793_sp
    real(sp), parameter :: HPI = 1.570796326794897_sp
    real(sp), parameter :: TWO_PI = 6.283185307179586_sp

    d = 10.0_sp
    select case (ch)
    ! ---- Uppercase A-Z ----
    case ('A')
      d = min(d_seg(x, y, 0.36_sp, 0.00_sp, 0.08_sp, 1.00_sp), &
              d_seg(x, y, 0.36_sp, 0.00_sp, 0.64_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.18_sp, 0.68_sp, 0.54_sp, 0.68_sp))
    case ('B')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.38_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.48_sp, 0.40_sp, 0.48_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 1.00_sp, 0.40_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.38_sp, 0.24_sp, 0.24_sp, -HPI, HPI))
      d = min(d, d_carc(x, y, 0.40_sp, 0.74_sp, 0.26_sp, -HPI, HPI))
    case ('C')
      d = min(d_carc(x, y, 0.36_sp, 0.28_sp, 0.28_sp, PI, 1.86_sp * PI), &
              d_seg(x, y, 0.08_sp, 0.28_sp, 0.08_sp, 0.72_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.14_sp * PI, PI))
    case ('D')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.34_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 1.00_sp, 0.34_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.34_sp, 0.30_sp, 0.30_sp, -HPI, 0.0_sp))
      d = min(d, d_seg(x, y, 0.64_sp, 0.30_sp, 0.64_sp, 0.70_sp))
      d = min(d, d_carc(x, y, 0.34_sp, 0.70_sp, 0.30_sp, 0.0_sp, HPI))
    case ('E')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.62_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.48_sp, 0.54_sp, 0.48_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 1.00_sp, 0.62_sp, 1.00_sp))
    case ('F')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.62_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.48_sp, 0.52_sp, 0.48_sp))
    case ('G')
      d = min(d_carc(x, y, 0.36_sp, 0.28_sp, 0.28_sp, PI, 1.86_sp * PI), &
              d_seg(x, y, 0.08_sp, 0.28_sp, 0.08_sp, 0.72_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.64_sp, 0.54_sp, 0.64_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.40_sp, 0.54_sp, 0.64_sp, 0.54_sp))
    case ('H')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.62_sp, 0.00_sp, 0.62_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.48_sp, 0.62_sp, 0.48_sp))
    case ('I')
      d = min(d_seg(x, y, 0.36_sp, 0.00_sp, 0.36_sp, 1.00_sp), &
              d_seg(x, y, 0.20_sp, 0.00_sp, 0.52_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.20_sp, 1.00_sp, 0.52_sp, 1.00_sp))
    case ('J')
      d = min(d_seg(x, y, 0.24_sp, 0.00_sp, 0.58_sp, 0.00_sp), &
              d_seg(x, y, 0.54_sp, 0.00_sp, 0.54_sp, 0.76_sp))
      d = min(d, d_carc(x, y, 0.32_sp, 0.76_sp, 0.22_sp, 0.0_sp, 0.94_sp * PI))
    case ('K')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.62_sp, 0.00_sp, 0.10_sp, 0.54_sp))
      d = min(d, d_seg(x, y, 0.26_sp, 0.38_sp, 0.64_sp, 1.00_sp))
    case ('L')
      d = min(d_seg(x, y, 0.12_sp, 0.00_sp, 0.12_sp, 1.00_sp), &
              d_seg(x, y, 0.12_sp, 1.00_sp, 0.62_sp, 1.00_sp))
    case ('M')
      d = min(d_seg(x, y, 0.04_sp, 1.00_sp, 0.04_sp, 0.00_sp), &
              d_seg(x, y, 0.04_sp, 0.00_sp, 0.36_sp, 0.64_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.64_sp, 0.68_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.68_sp, 0.00_sp, 0.68_sp, 1.00_sp))
    case ('N')
      d = min(d_seg(x, y, 0.10_sp, 1.00_sp, 0.10_sp, 0.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.62_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 1.00_sp, 0.62_sp, 0.00_sp))
    case ('O')
      d = min(d_carc(x, y, 0.36_sp, 0.28_sp, 0.28_sp, PI, TWO_PI), &
              d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.08_sp, 0.28_sp, 0.08_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.64_sp, 0.28_sp, 0.64_sp, 0.72_sp))
    case ('P')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.38_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.52_sp, 0.38_sp, 0.52_sp))
      d = min(d, d_carc(x, y, 0.38_sp, 0.26_sp, 0.26_sp, -HPI, HPI))
    case ('Q')
      d = min(d_carc(x, y, 0.36_sp, 0.28_sp, 0.28_sp, PI, TWO_PI), &
              d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.08_sp, 0.28_sp, 0.08_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.64_sp, 0.28_sp, 0.64_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.44_sp, 0.78_sp, 0.66_sp, 1.06_sp))
    case ('R')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.10_sp, 1.00_sp), &
              d_seg(x, y, 0.10_sp, 0.00_sp, 0.38_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.52_sp, 0.38_sp, 0.52_sp))
      d = min(d, d_carc(x, y, 0.38_sp, 0.26_sp, 0.26_sp, -HPI, HPI))
      d = min(d, d_seg(x, y, 0.38_sp, 0.52_sp, 0.64_sp, 1.00_sp))
    case ('S')
      d = min(d_carc(x, y, 0.36_sp, 0.25_sp, 0.25_sp, HPI, 1.86_sp * PI), &
              d_carc(x, y, 0.36_sp, 0.75_sp, 0.25_sp, -HPI, 0.86_sp * PI))
    case ('T')
      d = min(d_seg(x, y, 0.06_sp, 0.00_sp, 0.66_sp, 0.00_sp), &
              d_seg(x, y, 0.36_sp, 0.00_sp, 0.36_sp, 1.00_sp))
    case ('U')
      d = min(d_seg(x, y, 0.08_sp, 0.00_sp, 0.08_sp, 0.72_sp), &
              d_seg(x, y, 0.64_sp, 0.00_sp, 0.64_sp, 0.72_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.0_sp, PI))
    case ('V')
      d = min(d_seg(x, y, 0.08_sp, 0.00_sp, 0.36_sp, 1.00_sp), &
              d_seg(x, y, 0.64_sp, 0.00_sp, 0.36_sp, 1.00_sp))
    case ('W')
      d = min(d_seg(x, y, 0.04_sp, 0.00_sp, 0.19_sp, 1.00_sp), &
              d_seg(x, y, 0.19_sp, 1.00_sp, 0.36_sp, 0.38_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.38_sp, 0.53_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.53_sp, 1.00_sp, 0.68_sp, 0.00_sp))
    case ('X')
      d = min(d_seg(x, y, 0.08_sp, 0.00_sp, 0.64_sp, 1.00_sp), &
              d_seg(x, y, 0.64_sp, 0.00_sp, 0.08_sp, 1.00_sp))
    case ('Y')
      d = min(d_seg(x, y, 0.08_sp, 0.00_sp, 0.36_sp, 0.50_sp), &
              d_seg(x, y, 0.64_sp, 0.00_sp, 0.36_sp, 0.50_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.50_sp, 0.36_sp, 1.00_sp))
    case ('Z')
      d = min(d_seg(x, y, 0.08_sp, 0.00_sp, 0.64_sp, 0.00_sp), &
              d_seg(x, y, 0.64_sp, 0.00_sp, 0.08_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.08_sp, 1.00_sp, 0.64_sp, 1.00_sp))

    ! ---- Lowercase a-z (tall modern x-height = 0.32) ----
    case ('a')
      d = min(d_carc(x, y, 0.36_sp, 0.54_sp, 0.24_sp, 1.15_sp * PI, TWO_PI), &
              d_seg(x, y, 0.60_sp, 0.54_sp, 0.60_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.30_sp, 0.64_sp, 0.60_sp, 0.64_sp))
      d = min(d, d_carc(x, y, 0.30_sp, 0.82_sp, 0.18_sp, HPI, 1.5_sp * PI))
      d = min(d, d_seg(x, y, 0.30_sp, 1.00_sp, 0.60_sp, 1.00_sp))
    case ('b')
      d = min(d_seg(x, y, 0.12_sp, 0.00_sp, 0.12_sp, 1.00_sp), &
              d_seg(x, y, 0.12_sp, 0.32_sp, 0.36_sp, 0.32_sp))
      d = min(d, d_seg(x, y, 0.12_sp, 1.00_sp, 0.36_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, -HPI, 0.0_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 0.58_sp, 0.62_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.0_sp, HPI))
    case ('c')
      d = min(d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, PI, 1.85_sp * PI), &
              d_seg(x, y, 0.10_sp, 0.58_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.15_sp * PI, PI))
    case ('d')
      d = min(d_seg(x, y, 0.60_sp, 0.00_sp, 0.60_sp, 1.00_sp), &
              d_seg(x, y, 0.36_sp, 0.32_sp, 0.60_sp, 0.32_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 1.00_sp, 0.60_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, PI, 1.5_sp * PI))
      d = min(d, d_seg(x, y, 0.10_sp, 0.58_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, HPI, PI))
    case ('e')
      d = min(d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, PI, TWO_PI), &
              d_seg(x, y, 0.10_sp, 0.64_sp, 0.62_sp, 0.64_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 0.58_sp, 0.62_sp, 0.64_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.58_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.18_sp * PI, PI))
    case ('f')
      d = min(d_carc(x, y, 0.50_sp, 0.20_sp, 0.20_sp, PI, 1.72_sp * PI), &
              d_seg(x, y, 0.30_sp, 0.20_sp, 0.30_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.14_sp, 0.36_sp, 0.54_sp, 0.36_sp))
    case ('g')
      d = min(d_seg(x, y, 0.60_sp, 0.32_sp, 0.60_sp, 1.04_sp), &
              d_carc(x, y, 0.36_sp, 1.04_sp, 0.24_sp, 0.0_sp, 0.88_sp * PI))
      d = min(d, d_seg(x, y, 0.36_sp, 0.32_sp, 0.60_sp, 0.32_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.96_sp, 0.60_sp, 0.96_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.56_sp, 0.24_sp, PI, 1.5_sp * PI))
      d = min(d, d_seg(x, y, 0.12_sp, 0.56_sp, 0.12_sp, 0.72_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.72_sp, 0.24_sp, HPI, PI))
    case ('h')
      d = min(d_seg(x, y, 0.12_sp, 0.00_sp, 0.12_sp, 1.00_sp), &
              d_carc(x, y, 0.36_sp, 0.56_sp, 0.24_sp, PI, TWO_PI))
      d = min(d, d_seg(x, y, 0.60_sp, 0.56_sp, 0.60_sp, 1.00_sp))
    case ('i')
      d = min(d_seg(x, y, 0.36_sp, 0.34_sp, 0.36_sp, 1.00_sp), &
              d_seg(x, y, 0.22_sp, 0.34_sp, 0.36_sp, 0.34_sp))
      d = min(d, d_seg(x, y, 0.20_sp, 1.00_sp, 0.52_sp, 1.00_sp))
      d = min(d, d_pt(x, y, 0.36_sp, 0.10_sp) - 0.015_sp)
    case ('j')
      d = min(d_seg(x, y, 0.44_sp, 0.34_sp, 0.44_sp, 1.06_sp), &
              d_seg(x, y, 0.28_sp, 0.34_sp, 0.44_sp, 0.34_sp))
      d = min(d, d_carc(x, y, 0.24_sp, 1.06_sp, 0.20_sp, 0.0_sp, 0.86_sp * PI))
      d = min(d, d_pt(x, y, 0.44_sp, 0.10_sp) - 0.015_sp)
    case ('k')
      d = min(d_seg(x, y, 0.14_sp, 0.00_sp, 0.14_sp, 1.00_sp), &
              d_seg(x, y, 0.58_sp, 0.34_sp, 0.14_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.28_sp, 0.60_sp, 0.60_sp, 1.00_sp))
    case ('l')
      d = min(d_seg(x, y, 0.34_sp, 0.00_sp, 0.34_sp, 0.86_sp), &
              d_seg(x, y, 0.20_sp, 0.00_sp, 0.34_sp, 0.00_sp))
      d = min(d, d_carc(x, y, 0.48_sp, 0.86_sp, 0.14_sp, HPI, PI))
      d = min(d, d_seg(x, y, 0.48_sp, 1.00_sp, 0.56_sp, 1.00_sp))
    case ('m')
      d = min(d_seg(x, y, 0.04_sp, 0.32_sp, 0.04_sp, 1.00_sp), &
              d_carc(x, y, 0.20_sp, 0.48_sp, 0.16_sp, PI, TWO_PI))
      d = min(d, d_seg(x, y, 0.36_sp, 0.48_sp, 0.36_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.52_sp, 0.48_sp, 0.16_sp, PI, TWO_PI))
      d = min(d, d_seg(x, y, 0.68_sp, 0.48_sp, 0.68_sp, 1.00_sp))
    case ('n')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.12_sp, 1.00_sp), &
              d_carc(x, y, 0.36_sp, 0.56_sp, 0.24_sp, PI, TWO_PI))
      d = min(d, d_seg(x, y, 0.60_sp, 0.56_sp, 0.60_sp, 1.00_sp))
    case ('o')
      d = min(d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, PI, TWO_PI), &
              d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.10_sp, 0.58_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 0.58_sp, 0.62_sp, 0.74_sp))
    case ('p')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.12_sp, 1.28_sp), &
              d_seg(x, y, 0.12_sp, 0.32_sp, 0.36_sp, 0.32_sp))
      d = min(d, d_seg(x, y, 0.12_sp, 1.00_sp, 0.36_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, -HPI, 0.0_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 0.58_sp, 0.62_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.0_sp, HPI))
    case ('q')
      d = min(d_seg(x, y, 0.60_sp, 0.32_sp, 0.60_sp, 1.28_sp), &
              d_seg(x, y, 0.36_sp, 0.32_sp, 0.60_sp, 0.32_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 1.00_sp, 0.60_sp, 1.00_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.58_sp, 0.26_sp, PI, 1.5_sp * PI))
      d = min(d, d_seg(x, y, 0.10_sp, 0.58_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, HPI, PI))
    case ('r')
      d = min(d_seg(x, y, 0.18_sp, 0.32_sp, 0.18_sp, 1.00_sp), &
              d_carc(x, y, 0.42_sp, 0.56_sp, 0.24_sp, PI, 1.72_sp * PI))
    case ('s')
      d = min(d_carc(x, y, 0.36_sp, 0.49_sp, 0.17_sp, HPI, 1.85_sp * PI), &
              d_carc(x, y, 0.36_sp, 0.83_sp, 0.17_sp, -HPI, 0.85_sp * PI))
    case ('t')
      d = min(d_seg(x, y, 0.34_sp, 0.10_sp, 0.34_sp, 0.84_sp), &
              d_carc(x, y, 0.50_sp, 0.84_sp, 0.16_sp, HPI, PI))
      d = min(d, d_seg(x, y, 0.50_sp, 1.00_sp, 0.58_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.16_sp, 0.34_sp, 0.56_sp, 0.34_sp))
    case ('u')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.12_sp, 0.76_sp), &
              d_carc(x, y, 0.36_sp, 0.76_sp, 0.24_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.60_sp, 0.32_sp, 0.60_sp, 1.00_sp))
    case ('v')
      d = min(d_seg(x, y, 0.10_sp, 0.32_sp, 0.36_sp, 1.00_sp), &
              d_seg(x, y, 0.62_sp, 0.32_sp, 0.36_sp, 1.00_sp))
    case ('w')
      d = min(d_seg(x, y, 0.04_sp, 0.32_sp, 0.19_sp, 1.00_sp), &
              d_seg(x, y, 0.19_sp, 1.00_sp, 0.36_sp, 0.52_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.52_sp, 0.53_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.53_sp, 1.00_sp, 0.68_sp, 0.32_sp))
    case ('x')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.60_sp, 1.00_sp), &
              d_seg(x, y, 0.60_sp, 0.32_sp, 0.12_sp, 1.00_sp))
    case ('y')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.36_sp, 0.94_sp), &
              d_seg(x, y, 0.60_sp, 0.32_sp, 0.22_sp, 1.28_sp))
    case ('z')
      d = min(d_seg(x, y, 0.12_sp, 0.32_sp, 0.60_sp, 0.32_sp), &
              d_seg(x, y, 0.60_sp, 0.32_sp, 0.12_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.12_sp, 1.00_sp, 0.60_sp, 1.00_sp))

    ! ---- Digits 0-9 ----
    case ('0')
      d = min(d_carc(x, y, 0.36_sp, 0.28_sp, 0.28_sp, PI, TWO_PI), &
              d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, 0.0_sp, PI))
      d = min(d, d_seg(x, y, 0.08_sp, 0.28_sp, 0.08_sp, 0.72_sp))
      d = min(d, d_seg(x, y, 0.64_sp, 0.28_sp, 0.64_sp, 0.72_sp))
      d = min(d, d_pt(x, y, 0.36_sp, 0.50_sp) - 0.01_sp)
    case ('1')
      d = min(d_seg(x, y, 0.38_sp, 0.00_sp, 0.38_sp, 1.00_sp), &
              d_seg(x, y, 0.20_sp, 0.18_sp, 0.38_sp, 0.00_sp))
      d = min(d, d_seg(x, y, 0.18_sp, 1.00_sp, 0.58_sp, 1.00_sp))
    case ('2')
      d = min(d_carc(x, y, 0.36_sp, 0.26_sp, 0.26_sp, 1.08_sp * PI, 2.12_sp * PI), &
              d_seg(x, y, 0.59_sp, 0.36_sp, 0.10_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 1.00_sp, 0.62_sp, 1.00_sp))
    case ('3')
      d = min(d_carc(x, y, 0.36_sp, 0.24_sp, 0.24_sp, 1.15_sp * PI, 2.50_sp * PI), &
              d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, -HPI, 0.90_sp * PI))
    case ('4')
      d = min(d_seg(x, y, 0.48_sp, 0.00_sp, 0.48_sp, 1.00_sp), &
              d_seg(x, y, 0.48_sp, 0.00_sp, 0.10_sp, 0.68_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.68_sp, 0.64_sp, 0.68_sp))
    case ('5')
      d = min(d_seg(x, y, 0.58_sp, 0.00_sp, 0.14_sp, 0.00_sp), &
              d_seg(x, y, 0.14_sp, 0.00_sp, 0.14_sp, 0.44_sp))
      d = min(d, d_seg(x, y, 0.14_sp, 0.44_sp, 0.36_sp, 0.44_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.72_sp, 0.28_sp, -HPI, 0.92_sp * PI))
    case ('6')
      d = min(d_carc(x, y, 0.38_sp, 0.28_sp, 0.28_sp, PI, 1.72_sp * PI), &
              d_seg(x, y, 0.10_sp, 0.28_sp, 0.10_sp, 0.74_sp))
      d = min(d, d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.0_sp, TWO_PI))
    case ('7')
      d = min(d_seg(x, y, 0.10_sp, 0.00_sp, 0.62_sp, 0.00_sp), &
              d_seg(x, y, 0.62_sp, 0.00_sp, 0.26_sp, 1.00_sp))
    case ('8')
      d = min(d_carc(x, y, 0.36_sp, 0.24_sp, 0.24_sp, 0.0_sp, TWO_PI), &
              d_carc(x, y, 0.36_sp, 0.74_sp, 0.26_sp, 0.0_sp, TWO_PI))
    case ('9')
      d = min(d_carc(x, y, 0.36_sp, 0.26_sp, 0.26_sp, 0.0_sp, TWO_PI), &
              d_seg(x, y, 0.62_sp, 0.26_sp, 0.62_sp, 0.72_sp))
      d = min(d, d_carc(x, y, 0.34_sp, 0.72_sp, 0.28_sp, 0.0_sp, 0.72_sp * PI))

    ! ---- Punctuation & UI Vector Icons ----
    case ('.')
      d = d_pt(x, y, 0.36_sp, 0.94_sp) - 0.02_sp
    case (',')
      d = d_seg(x, y, 0.38_sp, 0.92_sp, 0.28_sp, 1.14_sp)
    case (':')
      d = min(d_pt(x, y, 0.36_sp, 0.42_sp), d_pt(x, y, 0.36_sp, 0.92_sp)) - 0.02_sp
    case ('-')
      d = d_seg(x, y, 0.14_sp, 0.56_sp, 0.58_sp, 0.56_sp)
    case ('=')
      d = min(d_seg(x, y, 0.12_sp, 0.42_sp, 0.60_sp, 0.42_sp), &
              d_seg(x, y, 0.12_sp, 0.68_sp, 0.60_sp, 0.68_sp))
    case ('_')
      d = d_seg(x, y, 0.08_sp, 1.04_sp, 0.64_sp, 1.04_sp)
    case ('/')
      d = d_seg(x, y, 0.56_sp, 0.04_sp, 0.16_sp, 1.02_sp)
    case ('|')
      d = d_seg(x, y, 0.36_sp, 0.00_sp, 0.36_sp, 1.04_sp)
    case ('+')
      d = min(d_seg(x, y, 0.12_sp, 0.52_sp, 0.60_sp, 0.52_sp), &
              d_seg(x, y, 0.36_sp, 0.28_sp, 0.36_sp, 0.76_sp))
    case ('%')
      d = min(d_seg(x, y, 0.60_sp, 0.04_sp, 0.12_sp, 0.98_sp), &
              d_carc(x, y, 0.22_sp, 0.22_sp, 0.13_sp, 0.0_sp, TWO_PI))
      d = min(d, d_carc(x, y, 0.50_sp, 0.80_sp, 0.13_sp, 0.0_sp, TWO_PI))
    case ('(')
      d = d_carc(x, y, 0.78_sp, 0.50_sp, 0.62_sp, 0.70_sp * PI, 1.30_sp * PI)
    case (')')
      d = d_carc(x, y, -0.06_sp, 0.50_sp, 0.62_sp, -0.30_sp * PI, 0.30_sp * PI)
    case ('&')
      d = min(d_carc(x, y, 0.32_sp, 0.22_sp, 0.18_sp, 0.75_sp * PI, 2.25_sp * PI), &
              d_carc(x, y, 0.30_sp, 0.76_sp, 0.24_sp, 0.20_sp * PI, 1.50_sp * PI))
      d = min(d, d_seg(x, y, 0.18_sp, 0.34_sp, 0.62_sp, 1.00_sp))
      d = min(d, d_seg(x, y, 0.62_sp, 0.56_sp, 0.42_sp, 0.96_sp))
    case ('?')
      d = min(d_carc(x, y, 0.36_sp, 0.24_sp, 0.24_sp, 1.05_sp * PI, 2.48_sp * PI), &
              d_seg(x, y, 0.36_sp, 0.48_sp, 0.36_sp, 0.68_sp))
      d = min(d, d_pt(x, y, 0.36_sp, 0.94_sp) - 0.02_sp)
    case ('>')
      d = min(d_seg(x, y, 0.22_sp, 0.20_sp, 0.52_sp, 0.50_sp), &
              d_seg(x, y, 0.52_sp, 0.50_sp, 0.22_sp, 0.80_sp))
    case ('<')
      d = min(d_seg(x, y, 0.52_sp, 0.20_sp, 0.22_sp, 0.50_sp), &
              d_seg(x, y, 0.22_sp, 0.50_sp, 0.52_sp, 0.80_sp))
    case ('~')  ! centered middot interpunct
      d = d_pt(x, y, 0.36_sp, 0.56_sp) - 0.025_sp
    case ('{')  ! vector left arrow
      d = min(d_seg(x, y, 0.12_sp, 0.52_sp, 0.62_sp, 0.52_sp), &
              d_seg(x, y, 0.32_sp, 0.30_sp, 0.12_sp, 0.52_sp))
      d = min(d, d_seg(x, y, 0.12_sp, 0.52_sp, 0.32_sp, 0.74_sp))
    case ('}')  ! vector right arrow
      d = min(d_seg(x, y, 0.10_sp, 0.52_sp, 0.60_sp, 0.52_sp), &
              d_seg(x, y, 0.40_sp, 0.30_sp, 0.60_sp, 0.52_sp))
      d = min(d, d_seg(x, y, 0.60_sp, 0.52_sp, 0.40_sp, 0.74_sp))
    case ('^')  ! vector up arrow
      d = min(d_seg(x, y, 0.36_sp, 0.12_sp, 0.36_sp, 0.88_sp), &
              d_seg(x, y, 0.18_sp, 0.34_sp, 0.36_sp, 0.12_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.12_sp, 0.54_sp, 0.34_sp))
    case ('`')  ! vector down arrow
      d = min(d_seg(x, y, 0.36_sp, 0.12_sp, 0.36_sp, 0.88_sp), &
              d_seg(x, y, 0.18_sp, 0.66_sp, 0.36_sp, 0.88_sp))
      d = min(d, d_seg(x, y, 0.36_sp, 0.88_sp, 0.54_sp, 0.66_sp))
    case ('[')
      d = min(d_seg(x, y, 0.28_sp, 0.08_sp, 0.28_sp, 0.92_sp), &
              d_seg(x, y, 0.28_sp, 0.08_sp, 0.48_sp, 0.08_sp))
      d = min(d, d_seg(x, y, 0.28_sp, 0.92_sp, 0.48_sp, 0.92_sp))
    case (']')
      d = min(d_seg(x, y, 0.44_sp, 0.08_sp, 0.44_sp, 0.92_sp), &
              d_seg(x, y, 0.24_sp, 0.08_sp, 0.44_sp, 0.08_sp))
      d = min(d, d_seg(x, y, 0.24_sp, 0.92_sp, 0.44_sp, 0.92_sp))
    case ('!')
      d = min(d_seg(x, y, 0.36_sp, 0.10_sp, 0.36_sp, 0.68_sp), &
              d_pt(x, y, 0.36_sp, 0.88_sp) - 0.025_sp)
    case ('#')
      d = min(d_seg(x, y, 0.24_sp, 0.12_sp, 0.20_sp, 0.88_sp), &
              d_seg(x, y, 0.50_sp, 0.12_sp, 0.46_sp, 0.88_sp))
      d = min(d, d_seg(x, y, 0.10_sp, 0.36_sp, 0.60_sp, 0.36_sp))
      d = min(d, d_seg(x, y, 0.08_sp, 0.64_sp, 0.58_sp, 0.64_sp))
    case ('*')
      d = min(d_seg(x, y, 0.36_sp, 0.22_sp, 0.36_sp, 0.62_sp), &
              d_seg(x, y, 0.18_sp, 0.32_sp, 0.54_sp, 0.52_sp))
      d = min(d, d_seg(x, y, 0.18_sp, 0.52_sp, 0.54_sp, 0.32_sp))
    case (';')
      d = min(d_pt(x, y, 0.36_sp, 0.36_sp) - 0.02_sp, &
              d_seg(x, y, 0.37_sp, 0.82_sp, 0.29_sp, 0.96_sp))
    case default
      d = 10.0_sp
    end select
  end function sdf_glyph

  !> Streaming zero-copy PNG chunk writer (computes CRC-32 without full-payload copy).
  subroutine write_chunk(u, ctype, payload, plen, ios)
    integer, intent(in) :: u, plen
    character(len=4), intent(in) :: ctype
    character(len=1), intent(in) :: payload(:)
    integer, intent(inout) :: ios
    character(len=1) :: len_b(4), hdr_b(4), crc_b(4)
    integer(i64) :: crc
    integer :: i

    call put_be32(len_b, int(plen, i64))
    do i = 1, 4
      hdr_b(i) = ctype(i:i)
    end do
    crc = crc32_update(M32, hdr_b, 4)
    if (plen > 0) crc = crc32_update(crc, payload, plen)
    crc = ieor(crc, M32)
    call put_be32(crc_b, crc)

    write(u, iostat=ios) len_b
    if (ios == 0) write(u, iostat=ios) hdr_b
    if (ios == 0 .and. plen > 0) write(u, iostat=ios) payload(1:plen)
    if (ios == 0) write(u, iostat=ios) crc_b
  end subroutine write_chunk

end module swirltran_png
