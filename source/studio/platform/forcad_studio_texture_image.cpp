// Keep the preflight policy and allocation failures inside the codec
// boundary. A C++ exception must never unwind into Fortran.
#include <QtCore/QBuffer>
#include <QtCore/QDir>
#include <QtCore/QFileInfo>
#include <QtCore/QtEndian>
#include <QtGui/QImageReader>
#include <memory>

namespace {
struct TextureBuffer {
    QImage image;
    QByteArray png;
};

// Inspect the container before invoking the codec. Keep only the chunks
// needed for pixel data, excluding compressed text and profiles as well.
bool pixelPng(QByteArray &bytes) {
    QByteArray clean;
    qsizetype keep = 0;
    bool data = false;
    for (qsizetype pos = 8; pos <= bytes.size() - 12;) {
        const auto *chunk = bytes.constData() + pos;
        const auto length = qFromBigEndian<quint32>(chunk);
        if (length > bytes.size() - pos - 12) return false;
        const QByteArrayView type(chunk + 4, 4);
        if (pos == 8 && (type != "IHDR" || length != 13 || uchar(chunk[16]) > 8)) return false;
        if (type == "IHDR" && pos != 8) return false;
        if (type == "acTL" || type == "fcTL" || type == "fdAT") return false;
        if (type == "IDAT") data = true;
        if ((chunk[4] & 32) && type != "tRNS" && type != "pHYs") {
            clean.append(bytes.constData() + keep, pos - keep);
            keep = pos + length + 12;
        }
        pos += length + 12;
        if (type == "IEND") {
            if (!data || length != 0 || pos != bytes.size() ||
                qFromBigEndian<quint32>(chunk + 8) != 0xae426082u) return false;
            if (keep > 0) {
                clean.append(bytes.constData() + keep, pos - keep);
                bytes.swap(clean);
            }
            return true;
        }
    }
    return false;
}
}

extern "C" int studio_texture_decode(const char *source, int length, int file, int maxBytes,
                                      int maxAxis, int maxPixels, void **handle, const uchar **pixels,
                                      int *width, int *height) try {
    QByteArray bytes;
    if (file) {
        const auto path = QDir::fromNativeSeparators(QString::fromUtf8(source, length));
        if (path.startsWith("//") || path.startsWith(':') || path.contains("://") ||
            path.contains(QChar::Null) || !QFileInfo(path).isFile()) return 1;
        QFile input(path);
        if (!input.open(QIODevice::ReadOnly) || input.isSequential()) return 1;
        const auto size = input.size();
        if (size <= 0 || size > maxBytes) return 2;
        bytes = input.read(size);
        if (bytes.size() != size || !input.atEnd()) return 1;
    } else {
        bytes = QByteArray::fromRawData(source, length);
    }

    QByteArray format;
    if (bytes.startsWith(QByteArrayLiteral("\x89PNG\r\n\x1a\n"))) {
        if (!pixelPng(bytes)) return 3;
        format = "png";
    } else if (file && bytes.startsWith("\xff\xd8") && bytes.endsWith("\xff\xd9")) {
        format = "jpeg";
    } else {
        return 3;
    }

    QBuffer input(&bytes);
    if (!input.open(QIODevice::ReadOnly)) return 1;
    QImageReader reader(&input, format);
    reader.setAutoDetectImageFormat(false);
    reader.setAutoTransform(true);
    const auto size = reader.size();
    if (size.isEmpty()) return 3;
    if (size.width() > maxAxis || size.height() > maxAxis) return 2;
    if (qint64(size.width()) * size.height() > maxPixels) {
        *width = size.width();
        *height = size.height();
        return 5;
    }
    auto image = reader.read();
    if (image.isNull() || (image.size() != size && image.size() != size.transposed())) return 3;
    const bool alpha = image.hasAlphaChannel();
    auto result = std::make_unique<TextureBuffer>();
    result->image = std::move(image).convertToFormat(QImage::Format_ARGB32);
    if (result->image.isNull()) return 6;
    if (alpha) {
        const auto *p = reinterpret_cast<const QRgb *>(result->image.constBits());
        for (int i = 0; i < size.width() * size.height(); ++i)
            if (qAlpha(p[i]) != 255) return 4;
    }
    *width = result->image.width();
    *height = result->image.height();
    *pixels = result->image.constBits();
    *handle = result.release();
    return 0;
} catch (const std::bad_alloc &) {
    return 6;
}

extern "C" int studio_texture_encode(const uchar *pixels, int width, int height,
                                     void **handle, const char **bytes, int *length) try {
    // A fresh image view prevents propagation of names, EXIF or other metadata.
    QImage image(pixels, width, height, QImage::Format_RGB32);
    auto result = std::make_unique<TextureBuffer>();
    QBuffer output(&result->png);
    if (!output.open(QIODevice::WriteOnly) || !image.save(&output, "PNG")) return 1;
    *length = int(result->png.size());
    *bytes = result->png.constData();
    *handle = result.release();
    return 0;
} catch (const std::bad_alloc &) {
    return 1;
}

extern "C" void studio_texture_free(void *handle) {
    delete static_cast<TextureBuffer *>(handle);
}
