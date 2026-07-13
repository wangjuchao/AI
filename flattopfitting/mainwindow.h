#ifndef MAINWINDOW_H
#define MAINWINDOW_H

#include <QMainWindow>
#include <QWidget>
#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QTextEdit>
#include <QLabel>
#include <QPushButton>
#include <QMessageBox>
#include <QPainter>
#include <QGroupBox>
#include <QSpinBox>
#include <QDoubleSpinBox>
#include <QCheckBox>
#include <QStatusBar>
#include <QSplitter>
#include <QFileDialog>
#include <QMenuBar>
#include <QMenu>
#include <QAction>
#include <QScrollArea>
#include <QTextStream>
#include <QPair>
#include <QVector>
#include <QDebug>

#include <vector>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <Eigen/Dense>

#include <cstdio>

// 多项式拟合类
class PolynomialFitter {
public:
    // 使用Eigen进行多项式拟合
    // 多项式拟合函数（修正版）
//    static std::vector<double> polyfit(const std::vector<double>& x,
//                                             const std::vector<double>& y,
//                                             int degree) {
//        // 输入验证
//        if (x.size() != y.size() || x.empty()) {
//            std::cerr << "Error: x and y must have same size and not empty" << std::endl;
//            return {};
//        }

//        if (degree < 0) {
//            std::cerr << "Error: degree must be non-negative" << std::endl;
//            return {};
//        }

//        if (x.size() <= static_cast<size_t>(degree)) {
//            std::cerr << "Error: insufficient data points for degree " << degree << std::endl;
//            return {};
//        }

//        int n = x.size();
//        int m = degree + 1;

//        // 1. 对 x 进行归一化（提高数值稳定性）
//        double x_mean = 0.0, x_std = 0.0;
//        for (double val : x) x_mean += val;
//        x_mean /= n;

//        for (double val : x) x_std += (val - x_mean) * (val - x_mean);
//        x_std = std::sqrt(x_std / n);

//        if (x_std < 1e-10) x_std = 1.0;  // 防止除零

//        // 2. 构造矩阵 A 和向量 b
//        Eigen::MatrixXd A(n, m);
//        Eigen::VectorXd b(n);

//        for (int i = 0; i < n; i++) {
//            double x_norm = (x[i] - x_mean) / x_std;
//            double power = 1.0;  // x_norm^0

//            for (int j = 0; j < m; j++) {
//                A(i, j) = power;
//                power *= x_norm;  // 累积计算 x_norm^j
//            }
//            b(i) = y[i];
//        }

//        // 3. 使用 QR 分解求解最小二乘问题
//        Eigen::VectorXd coeffs_norm = A.colPivHouseholderQr().solve(b);

//        // 4. 将归一化系数转换为原始系数
//        // 原始多项式: y = a0 + a1*(x-x_mean)/x_std + a2*((x-x_mean)/x_std)^2 + ...
//        // 展开后得到关于 x 的多项式系数

//        // 计算原始系数
//        Eigen::VectorXd coeffs_orig = Eigen::VectorXd::Zero(m);

//        for (int k = 0; k < m; k++) {
//            double a_k = coeffs_norm[k];
//            if (std::abs(a_k) < 1e-12) continue;  // 忽略很小的系数

//            // 展开 (x - x_mean)^k
//            for (int j = 0; j <= k; j++) {
//                // 二项式系数: C(k, j)
//                double binom = 1.0;
//                for (int i = 1; i <= j; i++) {
//                    binom *= (k - i + 1.0) / i;
//                }

//                // 项: a_k * C(k, j) * (-x_mean)^(k-j) * x^j / (x_std^k)
//                double term = a_k * binom *
//                         std::pow(-x_mean, k - j) *
//                         std::pow(x_std, -k);

//                coeffs_orig[j] += term;
//            }
//        }

//        // 5. 转换为 std::vector
//        std::vector<double> result(m);
//        for (int i = 0; i < m; i++) {
//            result[i] = coeffs_orig[i];
//        }

//        return result;
//    }
    static std::vector<double> polyfit(const std::vector<double>& x,
                                       const std::vector<double>& y,
                                       int degree) {
        if (x.size() != y.size() || x.size() <= degree) {
            return std::vector<double>();
        }

        int n = x.size();
        Eigen::MatrixXd A(n, degree + 1);
        Eigen::VectorXd b(n);

        // 构造矩阵A和向量b
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= degree; j++) {
                A(i, j) = std::pow(x[i], j);
            }
            b(i) = y[i];
        }

        // 使用最小二乘法求解：A^T * A * coeff = A^T * b
        Eigen::MatrixXd ATA = A.transpose() * A;
        Eigen::VectorXd ATb = A.transpose() * b;

        // 使用QR分解求解线性方程组
        Eigen::VectorXd coeffs = ATA.colPivHouseholderQr().solve(ATb);

        // 将系数转换为std::vector
        std::vector<double> result(coeffs.size());
        for (int i = 0; i < coeffs.size(); i++) {
            result[i] = coeffs[i];
        }

        return result;
    }

    // 计算多项式在x处的值
    static double polyval(const std::vector<double>& coeffs, double x) {
        double result = 0.0;
        double x_power = 1.0;

        for (size_t i = 0; i < coeffs.size(); i++) {
            result += coeffs[i] * x_power;
            x_power *= x;
        }

        return result;
    }

    // 计算一组x值的多项式值
    static std::vector<double> polyval(const std::vector<double>& coeffs,
                                       const std::vector<double>& x_vals) {
        std::vector<double> results;
        results.reserve(x_vals.size());

        for (double x : x_vals) {
            results.push_back(polyval(coeffs, x));
        }

        return results;
    }
};

// 数据处理类
class PeakProcessor {
private:
    // 查找平顶峰区域
    static std::vector<std::pair<int, int>> findFlatPeaks(const std::vector<double>& data,
                                                         double flatThreshold = 0.01,//平坦阈值
                                                         int minFlatWidth = 8) {//最小平坦宽度
        std::vector<std::pair<int, int>> peaks;
        int n = data.size();

        if (n < 3) return peaks;


        QVector<double> data2;
        for(int i = 0;i < data.size();i++)
        {
            data2.push_back(data.at(i));
        }

        // 使用相对容差1%
        double epsilon = 0.05;  // 1%的容差 0.0025

        auto peaks1 = PeakProcessor::detectFlatPeaks(data2, epsilon, 8);

        //qDebug() << "检测到的平顶峰区间:";
        for (const auto& peak : peaks1) {
//            qDebug() << "区间 [" << peak.first << "-" << peak.second << "]"
//                     << " 值范围: [" << data2[peak.first] << "-" << data2[peak.second] << "]";

            // 计算区间统计信息
            double sum = 0;
            double minVal = data2[peak.first];
            double maxVal = data2[peak.first];

            for (int i = peak.first; i <= peak.second; i++) {
                sum += data2[i];
                minVal = qMin(minVal, data2[i]);
                maxVal = qMax(maxVal, data2[i]);
            }

            double avg = sum / (peak.second - peak.first + 1);
//            qDebug() << "  平均值:" << avg
//                     << " 最小值:" << minVal
//                     << " 最大值:" << maxVal
//                     << " 波动范围:" << (maxVal - minVal);


            peaks.push_back((std::make_pair(peak.first, peak.second)));
        }
        return peaks;
    }

public:
    // 处理平顶峰
    static std::vector<double> processFlatPeaks(const std::vector<double>& data,
                                                int polyDegree = 3,
                                                double leftExpandRatio = 5,
                                                double rightExpandRatio = 5) {
        if (data.empty()) return data;

        std::vector<double> result = data;
        std::vector<std::pair<int, int>> peaks = findFlatPeaks(data);

        for (const auto& peak : peaks) {
            int peakStart = peak.first;
            int peakEnd = peak.second;
            int peakWidth = peakEnd - peakStart + 1;

            //找到平顶峰区间后 左右两边各找10个点进行找出是否有峰。如果有峰，则将平顶峰区间扩展到峰的两边。然后对扩展后的区间进行多项式拟合，替换原数据。
            for (size_t i = 0; i < 10; i++)
            {
                if((peakStart - i - 2 >= 0) && (data[peakStart - i - 1] > data[peakStart - i]) && (data[peakStart - i - 2] < data[peakStart - i - 1]))
                {
                    peakStart = peakStart - i - 1;
                    break;
                }
            }
            for (size_t i = 0; i < 10; i++)
            {
                if((peakEnd + i + 2 < data.size()) && (data[peakEnd + i + 1] > data[peakEnd + i]) && (data[peakEnd + i + 2] < data[peakEnd + i + 1]))
                {
                    peakEnd = peakEnd + i + 1;
                    break;
                }
            }


             qDebug() << "\n\n扩展平顶峰峰区间: " << peakStart << "-" << peakEnd << endl;
             int peakmid = (peakStart + peakEnd) / 2;
             qDebug() << "平顶峰峰中心: " << peakmid << " 平顶峰宽度:"<< peakWidth << endl;

            // 计算扩展范围
            int leftExpand = static_cast<int>(/*10*//*peakWidth / 2*/ leftExpandRatio-1);
            int rightExpand = static_cast<int>(/*10*//*peakWidth / 2*/ rightExpandRatio-1);
            qDebug() << "平顶峰峰扩展范围: " << leftExpand << " " << rightExpand << endl;

            int fitStart = std::max(0, peakStart - leftExpand);
            int fitEnd = std::min(static_cast<int>(data.size()) - 1, peakEnd + rightExpand);
            qDebug() << "平顶峰拟合范围: " << fitStart << " " << fitEnd << endl;

            // 提取拟合数据
            std::vector<double> x_fit1, y_fit1;
            for (int i = fitStart; i <= fitEnd; i++) {
                if(i > peakStart && i < peakEnd)
                {
                    x_fit1.push_back(i - fitStart);  // 从0开始
                    y_fit1.push_back(0x00);
                }else{
                    x_fit1.push_back(i - fitStart);  // 从0开始
                    y_fit1.push_back(data[i]);
                }
            }
            for (int i = fitStart; i <= fitEnd; i++) {
                qDebug() << "平顶峰拟合数据: " << x_fit1[i - fitStart] << "，" << y_fit1[i - fitStart] << endl;

            }

            std::vector<double> x_fit, y_fit;
            for (int i = 0; i < x_fit1.size(); i++) {
                if(y_fit1.at(i) == 0)
                {

                }else{
                    x_fit.push_back(x_fit1.at(i));
                    y_fit.push_back(y_fit1.at(i));
                }

            }
//            for (int i = 0; i < x_fit.size(); i++) {
//                qDebug() << "\n\n平顶峰最终拟合数据: " << x_fit[i] << "，" << y_fit[i] << endl;

//            }


            // 多项式拟合
            std::vector<double> coeffs = PolynomialFitter::polyfit(x_fit, y_fit, polyDegree);

            if (!coeffs.empty()) {
                // 替换平顶峰区域的数据
//                for (int i = peakStart; i <= peakEnd; i++) {
//                    double x = i - fitStart;  // 相对于拟合起点的x值
//                    result[i] = PolynomialFitter::polyval(coeffs, x);
//                    qDebug() << i << "点的值 " << result[i];
//                }

//                替换平顶峰左右整个区域的数据
                for (int i = fitStart; i <= fitEnd; i++) {
                    double x = i - fitStart;  // 相对于拟合起点的x值
                    result[i] = PolynomialFitter::polyval(coeffs, x);
                    qDebug() << i << "点的值 " << result[i];
                }
            }
        }
        for(int i=0;i<result.size();i++)
        {
            result[i] = std::max(0,static_cast<int>(result.at(i)));
        }

        return result;
    }

    // 获取检测到的平顶峰区域
    static std::vector<std::pair<int, int>> getPeakRegions(const std::vector<double>& data) {
        return findFlatPeaks(data);
    }

    // 计算数据统计信息
    static std::vector<double> calculateStatistics(const std::vector<double>& data) {
        if (data.empty()) return std::vector<double>(5, 0.0);

        double sum = 0.0;
        double minVal = data[0];
        double maxVal = data[0];

        for (double val : data) {
            sum += val;
            minVal = std::min(minVal, val);
            maxVal = std::max(maxVal, val);
        }

        double mean = sum / data.size();

        // 计算标准差
        double variance = 0.0;
        for (double val : data) {
            variance += (val - mean) * (val - mean);
        }
        variance /= data.size();
        double stddev = std::sqrt(variance);

        return {minVal, maxVal, mean, stddev, static_cast<double>(data.size())};
    }




    /**
 * 辅助函数：验证窗口是否构成有效的平顶峰
 */
   static bool isValidPeak(const QVector<double>& data, int start, int end, double epsilon) {
        int n = data.size();

        // 计算窗口内的平均高度
        double avgHeight = 0;
        for (int i = start; i <= end; i++) {
            avgHeight += data[i];
        }
        avgHeight /= (end - start + 1);

        // 检查左侧：窗口起始前应有明显下降
        bool leftValid = false;
        if (start == 0) {
            leftValid = true;  // 边界情况
        } else {
            // 窗口前的点应该明显低于窗口平均值
            double leftDrop = (avgHeight - data[start-1]) / avgHeight;
            leftValid = (leftDrop > epsilon);
        }

        // 检查右侧：窗口结束后应有明显下降
        bool rightValid = false;
        if (end == n - 1) {
            rightValid = true;  // 边界情况
        } else {
            // 窗口后的点应该明显低于窗口平均值
            double rightDrop = (avgHeight - data[end+1]) / avgHeight;
            rightValid = (rightDrop > epsilon);
        }

        return leftValid && rightValid;
    }


    /**
 * 基于滑动窗口容差的平顶峰检测算法
 * @param data 输入数据
 * @param epsilon 相对容差比例，默认0.01(1%)
 * @param minPlateauLength 最小平台长度，默认为3
 * @return 包含区间(startIndex, endIndex)的列表
 */
   static QVector<QPair<int, int>> findFlatPeaksByTolerance(
        const QVector<double>& data,
        double epsilon = 0.01,
        int minPlateauLength = 3)
    {
        QVector<QPair<int, int>> peakRanges;
        int n = data.size();

        if (n < 3) return peakRanges;  // 数据太短无法形成平台

        int i = 0;
        while (i < n) {
            // 1. 寻找局部峰值区域
            int windowStart = i;
            double windowMax = data[i];

            // 滑动窗口，寻找相对较高的平台区域
            while (i < n) {
                // 如果当前值比窗口最大值低太多，结束当前窗口
                if (data[i] < windowMax * (1.0 - epsilon * 2)) {
                    // 检查窗口是否满足平顶峰条件
                    if (i - windowStart >= minPlateauLength) {
                        // 验证是否为真正的峰值
                        if (isValidPeak(data, windowStart, i-1, epsilon)) {
                            peakRanges.append(qMakePair(windowStart, i-1));
                        }
                    }
                    break;
                }
                // 更新窗口最大值
                windowMax = qMax(windowMax, data[i]);
                i++;
            }
            // 处理末尾
            if (i == n && (i - windowStart >= minPlateauLength)) {
                if (isValidPeak(data, windowStart, i-1, epsilon)) {
                    peakRanges.append(qMakePair(windowStart, i-1));
                }
            }
            // 移动到下一个点
            if (i < n) i++;
        }

        return peakRanges;
    }

    /**
 * 更精确的平顶峰检测算法，考虑平台内的波动
 */
  static QVector<QPair<int, int>> findRobustFlatPeaks(
        const QVector<double>& data,
        double epsilon = 0.01,
        int minWidth = 3)
    {
        QVector<QPair<int, int>> peaks;
        int n = data.size();

        if (n < 3) return peaks;

        // 1. 计算数据的梯度（一阶差分）
        QVector<double> gradient;
        gradient.reserve(n-1);
        for (int i = 0; i < n-1; i++) {
            gradient.append(data[i+1] - data[i]);
        }

        // 2. 寻找平台区域
        int i = 1;  // 从第二个点开始
        while (i < n) {
            // 寻找梯度接近0的区域
            int flatStart = i;
            bool inFlatRegion = false;

            // 检查前一点是否比当前点低（上升趋势）
            if (i > 0 && data[i] > data[i-1]) {
                // 寻找平顶的开始
                while (i < n) {
                    // 检查梯度是否接近0（在容差范围内）
                    bool isFlat = false;
                    if (i < n-1) {
                        double grad = fabs(gradient[i-1]);
                        double relativeGrad = grad / (data[i] + 1e-6);  // 避免除以0
                        isFlat = (relativeGrad < epsilon);
                    }

                    if (isFlat) {
                        if (!inFlatRegion) {
                            flatStart = i;
                            inFlatRegion = true;
                        }
                    } else {
                        if (inFlatRegion) {
                            // 检查平顶的结束
                            int flatEnd = i - 1;

                            // 验证是否为峰值
                            if (flatEnd - flatStart + 1 >= minWidth) {
                                if (isValidPeakPlatform(data, flatStart, flatEnd, epsilon)) {
                                    peaks.append(qMakePair(flatStart, flatEnd));
                                }
                            }
                            inFlatRegion = false;
                        }
                    }
                    i++;
                }
            } else {
                i++;
            }
        }

        return peaks;
    }

    /**
 * 验证平台是否为峰值平台
 */
    static bool isValidPeakPlatform(
        const QVector<double>& data,
        int start, int end,
        double epsilon)
    {
        int n = data.size();

        // 计算平台的平均高度
        double platformAvg = 0;
        double platformMin = data[start];
        double platformMax = data[start];

        for (int i = start; i <= end; i++) {
            platformAvg += data[i];
            platformMin = qMin(platformMin, data[i]);
            platformMax = qMax(platformMax, data[i]);
        }
        platformAvg /= (end - start + 1);

        // 检查平台内部波动是否在容差范围内
        double platformRange = platformMax - platformMin;
        if (platformRange / platformAvg > epsilon * 2) {
            return false;  // 平台内部波动太大
        }

        // 检查左侧
        bool leftValid = false;
        if (start == 0) {
            leftValid = true;
        } else {
            // 左侧应明显低于平台
            double leftDrop = (platformAvg - data[start-1]) / platformAvg;
            leftValid = (leftDrop > epsilon);
        }

        // 检查右侧
        bool rightValid = false;
        if (end == n - 1) {
            rightValid = true;
        } else {
            // 右侧应明显低于平台
            double rightDrop = (platformAvg - data[end+1]) / platformAvg;
            rightValid = (rightDrop > epsilon);
        }

        return leftValid && rightValid;
    }

    // ============================================================
    //  平顶峰检测器
    //  算法：归一化一阶差分 + 高度/斜率双阈值 + 连续区间提取 + 近邻合并
    //
    //  索引说明：所有 start / end / peak_index 均为 0-based，
    //            与 data[] 数组下标完全对应。
    // ============================================================

    struct FlatPeak {
        int    start;       // 平顶区间起始索引（含）
        int    end;         // 平顶区间结束索引（含）
        int    width;       // 区间点数 = end - start + 1
        int    peak_index;  // 区间内最大值的精确索引
        double peak_value;  // 区间内最大值
        int    center;      // 区间中心 = (start + end) / 2
    };

    /**
 * @brief 检测输入序列中的平顶峰区间
 *
 * @param data          输入数据（任意量级，内部自动归一化）
 * @param height_ratio  高度阈值 [0,1]：归一化后 >= 此值才视为"高值区"
 *                      典型值 0.80~0.92
 * @param slope_thr     斜率阈值：相邻点归一化差分绝对值 <= 此值才视为"平坦"
 *                      典型值 0.003~0.010，数据抖动越大取越大
 * @param min_width     平顶区间最小点数，过滤噪声毛刺，典型值 5~15
 * @param gap_thr       近邻合并距离：两段平顶间隔 <= 此值则合并（处理双肩峰）
 *                      典型值 5~20
 * @return              检测到的平顶峰列表，按 start 升序排列
 */
static    std::vector<FlatPeak> findFlatPeaks2(
        const std::vector<double>& data,
        double height_ratio = 0.85,
        double slope_thr    = 0.005,
        int    min_width    = 8,
        int    gap_thr      = 15)
    {
        const int n = static_cast<int>(data.size());
        if (n < 2) return {};

        // ---- Step 1: 归一化到 [0, 1] ----
        double y_min = *std::min_element(data.begin(), data.end());
        double y_max = *std::max_element(data.begin(), data.end());
        if (y_max - y_min < 1e-12) return {};

        std::vector<double> y_norm(n);
        for (int i = 0; i < n; i++)
            y_norm[i] = (data[i] - y_min) / (y_max - y_min);

        // ---- Step 2: 一阶差分（近似局部斜率）----
        // diff[i] = y_norm[i+1] - y_norm[i]，正=上升，负=下降，≈0=平坦
        std::vector<double> diff(n - 1);
        for (int i = 0; i < n - 1; i++)
            diff[i] = y_norm[i + 1] - y_norm[i];

        // ---- Step 3: 逐点打标记 ----
        // mask[i]=true 要求同时满足：高度足够 AND 斜率足够小
        // 注：mask[n-1] 恒为 false（diff 长度只有 n-1）
        std::vector<bool> flat_mask(n, false);
        for (int i = 0; i < n - 1; i++) {
            bool is_high = (y_norm[i] >= height_ratio);
            bool is_flat = (std::fabs(diff[i]) <= slope_thr);
            flat_mask[i] = is_high && is_flat;
        }

        // ---- Step 4: 提取连续满足条件的区间 ----
        auto make_peak = [&](int s, int e) -> FlatPeak {
            int    pi = s;
            double pv = data[s];
            for (int j = s + 1; j <= e; j++) {
                if (data[j] > pv) { pv = data[j]; pi = j; }
            }
            FlatPeak fp;
            fp.start      = s;
            fp.end        = e;
            fp.width      = e - s + 1;
            fp.peak_index = pi;
            fp.peak_value = pv;
            fp.center     = (s + e) / 2;
            return fp;
        };

        std::vector<FlatPeak> segs;
        bool in_seg    = false;
        int  seg_start = 0;

        for (int i = 0; i < n; i++) {
            if (flat_mask[i] && !in_seg) {
                seg_start = i;
                in_seg    = true;
            } else if (!flat_mask[i] && in_seg) {
                int seg_end = i - 1;
                in_seg      = false;
                if (seg_end - seg_start + 1 >= min_width)
                    segs.push_back(make_peak(seg_start, seg_end));
            }
        }
        // 处理序列末尾仍在区间内的情况
        if (in_seg && (n - 1 - seg_start + 1) >= min_width)
            segs.push_back(make_peak(seg_start, n - 1));

        if (segs.empty()) return {};

        // ---- Step 5: 合并近邻段（处理双肩峰 / 顶部轻微凹陷）----
        std::vector<FlatPeak> merged;
        merged.push_back(segs[0]);

        for (int i = 1; i < static_cast<int>(segs.size()); i++) {
            FlatPeak& prev = merged.back();
            int gap = segs[i].start - prev.end;

            if (gap <= gap_thr) {
                // 扩展区间至当前段结束位置，重新扫描峰值
                int new_e = segs[i].end;
                FlatPeak mp = make_peak(prev.start, new_e);
                prev = mp;
            } else {
                merged.push_back(segs[i]);
            }
        }

        return merged;
    }

    // ---- 打印辅助 ----
    static void printPeaks(const std::vector<FlatPeak>& peaks,
                           const std::vector<double>&   data)
    {
        if (peaks.empty()) {
            printf("  (未检测到平顶峰，请调整参数)\n");
            return;
        }
        printf("  %-4s  %-8s  %-8s  %-7s  %-12s  %-14s  %-7s\n",
               "峰", "start", "end", "width", "peak_index", "peak_value", "center");
        printf("  %s\n", std::string(70, '-').c_str());
        for (int i = 0; i < static_cast<int>(peaks.size()); i++) {
            const FlatPeak& p = peaks[i];
            printf("  %-4d  %-8d  %-8d  %-7d  %-12d  %-14.0f  %-7d\n",
                   i + 1, p.start, p.end, p.width,
                   p.peak_index, p.peak_value, p.center);
            // 端点值，方便人工核查
            printf("        data[%d]=%.0f  data[%d]=%.0f  data[peak=%d]=%.0f\n",
                   p.start, data[p.start],
                   p.end,   data[p.end],
                   p.peak_index, data[p.peak_index]);
        }
    }

    /**
 * 主函数：综合平顶峰检测
 */
   static QVector<QPair<int, int>> detectFlatPeaks(
        const QVector<double>& data,
        double epsilon = 0.01,
        int minWidth = 3)
    {

        std::vector<double> data1;
        for(int i = 0;i < data.size();i++)
        {
            data1.push_back(data.at(i));
        }
        // ---------- 调用检测函数 ----------
//        std::vector<FlatPeak> peaks = findFlatPeaks2(
//            data1,
//            0.85,   // height_ratio：峰值85%以上才算高峰区
//            0.010,  // slope_thr：归一化斜率绝对值 < 0.003 才算平坦
//            8,      // min_width：至少8个点才算有效平顶
//            15      // gap_thr：间距≤15个点的两段合并
//            );

        // ---------- 根据 data1 寻找大于800万的区间 ----------
        std::vector<FlatPeak> peaks;
        const double THRESHOLD = 8000000.0;
        int n = static_cast<int>(data1.size());
        int i = 0;
        while (i < n)
        {
            // 跳过不满足阈值的点
            while (i < n && data1[i] <= THRESHOLD)
                i++;
            if (i >= n)
                break;

            int seg_start = i;

            // 找到连续大于阈值的区间
            while (i < n && data1[i] > THRESHOLD)
                i++;
            int seg_end = i - 1;

            FlatPeak p;
            p.start = seg_start;
            p.end = seg_end;
            p.width = seg_end - seg_start + 1;

            // 找区间内最大值及其索引
            double max_val = data1[seg_start];
            int max_idx = seg_start;
            for (int k = seg_start; k <= seg_end; k++)
            {
                if (data1[k] > max_val)
                {
                    max_val = data1[k];
                    max_idx = k;
                }
            }
            p.peak_index = max_idx;
            p.peak_value = max_val;
            p.center = (seg_start + seg_end) / 2;

            peaks.push_back(p);
        }

        QVector<QPair<int, int>> allPeaks;

        // ---------- 输出结果 ----------
        printf("共检测到 %d 个平顶峰:\n", (int)peaks.size());
        for (int i = 0; i < (int)peaks.size(); i++) {
            const FlatPeak& p = peaks[i];
            printf("  峰 %d: 区间=[%d, %d]  宽度=%d点  中心=%d  峰值=%.0f\n",
                   i + 1, p.start, p.end, p.width, p.center, p.peak_value);
             QVector<QPair<int, int>> peakRanges;
             peakRanges.append(qMakePair(std::max(0,p.start-2),std::min(static_cast<size_t>(p.end+2),data1.size())));
             allPeaks.append(peakRanges);
        }


        printf("=== 方案A：精确平台（slope_thr=0.003，只检测极平坦段）===\n");
        {
            auto peaks = findFlatPeaks2(data1, 0.85, 0.003, 8, 15);
            printPeaks(peaks, data1);
        }

        printf("\n=== 方案B：包含驼峰顶合并（slope_thr=0.003 + gap_thr=3）===\n");
        {
            // slope_thr 保持严格，但把平台(238-247)和驼峰顶(248-250)
            // 用 gap_thr=3 合并成一个完整峰区间
            auto peaks = findFlatPeaks2(data1, 0.85, 0.003, 3, 3);
            printPeaks(peaks, data1);
        }

        printf("\n=== 方案C：放宽斜率（slope_thr=0.008，覆盖驼峰顶整段）===\n");
        {
            auto peaks = findFlatPeaks2(data1, 0.85, 0.008, 8, 15);
            printPeaks(peaks, data1);
        }

    return allPeaks;


        /*
        // 使用两种方法检测，取交集
        auto peaks1 = findFlatPeaksByTolerance(data, epsilon, minWidth);
        auto peaks2 = findRobustFlatPeaks(data, epsilon, minWidth);

        // 合并结果（去除重叠区间）
        QVector<QPair<int, int>> allPeaks = peaks1;
//        QVector<QPair<int, int>> allPeaks = peaks2;

        for (const auto& peak2 : peaks2) {
            bool overlapped = false;
            for (const auto& peak1 : peaks1) {
                // 检查区间是否重叠
                if (!(peak2.second < peak1.first || peak2.first > peak1.second)) {
                    overlapped = true;
                    break;
                }
            }
            if (!overlapped) {
                allPeaks.append(peak2);
            }
        }

        // 按起始位置排序
        std::sort(allPeaks.begin(), allPeaks.end(),
                  [](const QPair<int, int>& a, const QPair<int, int>& b) {
                      return a.first < b.first;
                  });

        return allPeaks;


        */
    }

};

// 自定义绘图控件
class PlotWidget : public QWidget {
    Q_OBJECT

public:
    PlotWidget(QWidget *parent = nullptr, const QString &title = "Plot")
        : QWidget(parent), m_title(title), m_showGrid(true), m_showLegend(true) {
        setMinimumSize(400, 300);
        setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);

        // 设置颜色
        m_backgroundColor = QColor(25, 25, 25);
        m_gridColor = QColor(50, 50, 50);
        m_textColor = Qt::white;
        m_originalColor = QColor(0, 150, 255);
        m_fittedColor = QColor(255, 100, 100);
        m_peakRegionColor = QColor(255, 200, 0, 100);
    }

    void setData(const std::vector<double> &originalData,
                 const std::vector<double> &fittedData = std::vector<double>(),
                 const std::vector<std::pair<int, int>> &peakRegions = {}) {
        m_originalData = originalData;
        m_fittedData = fittedData;
        m_peakRegions = peakRegions;
        update();
    }

    void setTitle(const QString &title) {
        m_title = title;
        update();
    }

    void setShowGrid(bool show) {
        m_showGrid = show;
        update();
    }

    void setShowLegend(bool show) {
        m_showLegend = show;
        update();
    }

    QSize minimumSizeHint() const override {
        return QSize(200, 150);
    }

protected:
    void paintEvent(QPaintEvent *event) override {
        Q_UNUSED(event);
        QPainter painter(this);
        painter.setRenderHint(QPainter::Antialiasing, true);

        // 绘制背景
        painter.fillRect(rect(), m_backgroundColor);

        if (m_originalData.empty()) {
            painter.setPen(m_textColor);
            painter.drawText(rect(), Qt::AlignCenter, m_title + "\n(No data)");
            return;
        }

        // 计算绘图区域
        int padding = 50;
        int plotLeft = padding;
        int plotTop = padding;
        int plotWidth = width() - 2 * padding;
        int plotHeight = height() - 2 * padding;

        if (plotWidth <= 0 || plotHeight <= 0) return;

        // 计算数据范围
        auto[minVal, maxVal] = std::minmax_element(m_originalData.begin(), m_originalData.end());
        double dataMin = *minVal;
        double dataMax = *maxVal;

        if (!m_fittedData.empty()) {
            auto[minFit, maxFit] = std::minmax_element(m_fittedData.begin(), m_fittedData.end());
            dataMin = std::min(dataMin, *minFit);
            dataMax = std::max(dataMax, *maxFit);
        }

        double yRange = dataMax - dataMin;
        if (yRange < 1e-10) yRange = 1.0;

        // 绘制网格
        if (m_showGrid) {
            painter.setPen(QPen(m_gridColor, 1, Qt::DotLine));

            // 垂直网格
            for (int i = 0; i <= 10; i++) {
                int x = plotLeft + i * plotWidth / 10;
                painter.drawLine(x, plotTop, x, plotTop + plotHeight);
            }

            // 水平网格
            for (int i = 0; i <= 10; i++) {
                int y = plotTop + i * plotHeight / 10;
                painter.drawLine(plotLeft, y, plotLeft + plotWidth, y);
            }
        }

        // 绘制坐标轴
        painter.setPen(QPen(m_textColor, 2));
        painter.drawLine(plotLeft, plotTop + plotHeight, plotLeft + plotWidth, plotTop + plotHeight); // X轴
        painter.drawLine(plotLeft, plotTop, plotLeft, plotTop + plotHeight); // Y轴

        // 绘制坐标轴标签
        painter.setPen(m_textColor);
        painter.drawText(plotLeft + plotWidth + 5, plotTop + plotHeight + 15, "Index");
        painter.drawText(plotLeft - 20, plotTop - 10, "Value");

        // 绘制标题
        QFont titleFont = painter.font();
        titleFont.setBold(true);
        titleFont.setPointSize(10);
        painter.setFont(titleFont);
        painter.drawText(QRect(0, 5, width(), 30), Qt::AlignCenter, m_title);
        painter.setFont(QFont());

        // 绘制峰值区域
        painter.setBrush(QBrush(m_peakRegionColor));
        painter.setPen(Qt::NoPen);
        for (const auto& region : m_peakRegions) {
            int startX = plotLeft + static_cast<int>(static_cast<double>(region.first) /
                          (m_originalData.size() - 1) * plotWidth);
            int endX = plotLeft + static_cast<int>(static_cast<double>(region.second) /
                        (m_originalData.size() - 1) * plotWidth);
            painter.drawRect(startX, plotTop, endX - startX, plotHeight);
        }

        // 绘制数据
        drawData(painter, m_originalData, m_originalColor, dataMin, yRange,
                 plotLeft, plotTop, plotWidth, plotHeight);

        if (!m_fittedData.empty()) {
            drawData(painter, m_fittedData, m_fittedColor, dataMin, yRange,
                     plotLeft, plotTop, plotWidth, plotHeight);
        }

        // 绘制图例
        if (m_showLegend) {
            drawLegend(painter, plotLeft, plotTop);
        }
    }

private:
    void drawData(QPainter &painter, const std::vector<double> &data,
                  const QColor &color, double dataMin, double yRange,
                  int plotLeft, int plotTop, int plotWidth, int plotHeight) {
        if (data.empty()) return;

        QPainterPath path;
        QPen pen(color, 2);
        painter.setPen(pen);

        for (size_t i = 0; i < data.size(); i++) {
            double normalizedX = static_cast<double>(i) / (data.size() - 1);
            double normalizedY = (data[i] - dataMin) / yRange;

            int x = plotLeft + static_cast<int>(normalizedX * plotWidth);
            int y = plotTop + plotHeight - static_cast<int>(normalizedY * plotHeight);

            if (i == 0) {
                path.moveTo(x, y);
            } else {
                path.lineTo(x, y);
            }
        }

        painter.drawPath(path);

        // 绘制数据点
        painter.setBrush(color);
        for (size_t i = 0; i < data.size(); i += std::max<size_t>(1, data.size() / 20)) {
            double normalizedX = static_cast<double>(i) / (data.size() - 1);
            double normalizedY = (data[i] - dataMin) / yRange;

            int x = plotLeft + static_cast<int>(normalizedX * plotWidth);
            int y = plotTop + plotHeight - static_cast<int>(normalizedY * plotHeight);

            painter.drawEllipse(x - 2, y - 2, 4, 4);
        }
    }

    void drawLegend(QPainter &painter, int x, int y) {
        int legendX = x + 10;
        int legendY = y + 20;
        int lineHeight = 20;

        QFont font = painter.font();
        font.setPointSize(8);
        painter.setFont(font);

        // 原始数据图例
        painter.setPen(QPen(m_originalColor, 2));
        painter.drawLine(legendX, legendY, legendX + 20, legendY);
        painter.setPen(m_textColor);
        painter.drawText(legendX + 25, legendY + 4, "Original");

        if (!m_fittedData.empty()) {
            // 拟合数据图例
            painter.setPen(QPen(m_fittedColor, 2));
            painter.drawLine(legendX, legendY + lineHeight, legendX + 20, legendY + lineHeight);
            painter.setPen(m_textColor);
            painter.drawText(legendX + 25, legendY + lineHeight + 4, "Fitted");

            // 峰值区域图例
            painter.setBrush(QBrush(m_peakRegionColor));
            painter.setPen(Qt::NoPen);
            painter.drawRect(legendX, legendY + 2 * lineHeight - 8, 20, 16);
            painter.setPen(m_textColor);
            painter.drawText(legendX + 25, legendY + 2 * lineHeight + 4, "Peak Region");
        }
    }

    std::vector<double> m_originalData;
    std::vector<double> m_fittedData;
    std::vector<std::pair<int, int>> m_peakRegions;
    QString m_title;

    bool m_showGrid;
    bool m_showLegend;

    QColor m_backgroundColor;
    QColor m_gridColor;
    QColor m_textColor;
    QColor m_originalColor;
    QColor m_fittedColor;
    QColor m_peakRegionColor;
};

// 主窗口
QT_BEGIN_NAMESPACE
namespace Ui { class MainWindow; }
QT_END_NAMESPACE

class MainWindow : public QMainWindow
{
    Q_OBJECT

public:
//    MainWindow(QWidget *parent = nullptr);
    MainWindow(QWidget *parent = nullptr) : QMainWindow(parent) {
        setupUI();
        setupMenu();
        setupConnections();
        setWindowTitle("平顶峰处理工具");
        resize(1200, 800);
    }

    ~MainWindow();

private slots:
    void processData() {
        QString inputText = m_inputTextEdit->toPlainText().trimmed();
        if (inputText.isEmpty()) {
            QMessageBox::warning(this, "警告", "请输入数据");
            return;
        }

        // 解析输入数据
        QStringList strList = inputText.split(QRegExp("[,\\s]+"), QString::SkipEmptyParts);
        std::vector<double> data;
        bool ok = true;

        for (const QString &str : strList) {
            double value = str.toDouble(&ok);
            if (!ok) {
                QMessageBox::warning(this, "错误", QString("无效数字: %1").arg(str));
                return;
            }
            data.push_back(value);
        }


        if (data.empty()) {
            QMessageBox::warning(this, "警告", "没有有效数据");
            return;
        }

        m_originalData = data;

        // 获取参数
        int polyDegree = m_polyDegreeSpin->value();
        double leftExpand = m_leftExpandSpin->value();
        double rightExpand = m_rightExpandSpin->value();

        // 处理数据
        std::vector<double> processedData = PeakProcessor::processFlatPeaks(
            data, polyDegree, leftExpand, rightExpand);

        m_processedData = processedData;

        // 获取峰值区域用于显示
        m_peakRegions = PeakProcessor::getPeakRegions(data);

        // 更新输出
        updateOutput();

        // 更新图表
        m_originalPlot->setData(m_originalData, std::vector<double>(), m_peakRegions);
        m_processedPlot->setData(m_originalData, m_processedData, m_peakRegions);

        // 更新统计信息
        updateStatistics();

        m_statusBar->showMessage(QString("处理完成。检测到 %1 个平顶峰区域").arg(m_peakRegions.size()));
    }

    void clearData() {
        m_inputTextEdit->clear();
        m_outputTextEdit->clear();
        m_originalData.clear();
        m_processedData.clear();
        m_peakRegions.clear();

        m_originalPlot->setData(std::vector<double>());
        m_processedPlot->setData(std::vector<double>());

        m_statusBar->showMessage("已清空");
    }

    void loadExampleData() {
        QString exampleData =
            "1.2, 2.3, 3.5, 4.7, 5.8, 6.5, 7.0, 7.2, 7.2, 7.2, 7.2, 7.1, "
            "6.5, 5.8, 4.9, 4.0, 3.5, 3.5, 3.5, 3.4, 2.8, 2.1, 1.5, 1.0, "
            "0.8, 1.2, 2.5, 4.0, 5.5, 6.8, 7.5, 7.8, 7.8, 7.8, 7.7, 7.0, "
            "6.0, 4.8, 3.5, 2.5, 2.5, 2.5, 2.5, 2.4, 2.0, 1.5, 1.0";

        m_inputTextEdit->setPlainText(exampleData);
        m_statusBar->showMessage("示例数据已加载");
    }

    void exportData() {
        QString fileName = QFileDialog::getSaveFileName(this, "导出数据", "", "文本文件 (*.txt);;所有文件 (*)");
        if (fileName.isEmpty()) return;

        QFile file(fileName);
        if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {
            QMessageBox::warning(this, "错误", "无法打开文件进行写入");
            return;
        }

        QTextStream out(&file);
        out << "原始数据: ";
        for (size_t i = 0; i < m_originalData.size(); i++) {
            out << m_originalData[i];
            if (i < m_originalData.size() - 1) out << ", ";
        }
        out << "\n\n处理后的数据: ";
        for (size_t i = 0; i < m_processedData.size(); i++) {
            out << m_processedData[i];
            if (i < m_processedData.size() - 1) out << ", ";
        }

        file.close();
        m_statusBar->showMessage("数据已导出到: " + fileName);
    }

    void about() {
        QMessageBox::about(this, "关于平顶峰处理工具",
                           "<h3>平顶峰处理工具</h3>"
                           "<p>版本 1.0</p>"
                           "<p>本工具用于检测和处理数据中的平顶峰区域。</p>"
                           "<p>功能：</p>"
                           "<ul>"
                           "<li>检测数据中的平顶峰区域</li>"
                           "<li>在平顶峰两侧扩展一定比例的数据点</li>"
                           "<li>使用多项式拟合扩展区域</li>"
                           "<li>用拟合结果替换原始平顶峰数据</li>"
                           "<li>可视化显示原始和处理后数据</li>"
                           "</ul>"
                           "<p>基于Eigen库进行多项式拟合计算</p>");
    }

private:
    void setupUI() {
        QWidget *centralWidget = new QWidget(this);
        setCentralWidget(centralWidget);

        QVBoxLayout *mainLayout = new QVBoxLayout(centralWidget);

        // 参数设置区域
        QGroupBox *paramGroup = new QGroupBox("处理参数");
        QHBoxLayout *paramLayout = new QHBoxLayout;

        QLabel *polyLabel = new QLabel("多项式阶数:");
        m_polyDegreeSpin = new QSpinBox;
        m_polyDegreeSpin->setRange(1, 5);
        m_polyDegreeSpin->setValue(4);
        m_polyDegreeSpin->setToolTip("多项式拟合的阶数，通常2-3阶效果最佳");

        QLabel *leftLabel = new QLabel("左侧扩展点数:");
        m_leftExpandSpin = new QDoubleSpinBox;
        m_leftExpandSpin->setRange(1, 100);
        m_leftExpandSpin->setSingleStep(1);
        m_leftExpandSpin->setValue(10);
        m_leftExpandSpin->setToolTip("向左扩展的平顶峰点数");

        QLabel *rightLabel = new QLabel("右侧扩展点数:");
        m_rightExpandSpin = new QDoubleSpinBox;
        m_rightExpandSpin->setRange(1, 100);
        m_rightExpandSpin->setSingleStep(1);
        m_rightExpandSpin->setValue(10);
        m_rightExpandSpin->setToolTip("向右扩展的平顶峰点数");

        m_showGridCheck = new QCheckBox("显示网格");
        m_showGridCheck->setChecked(true);

        m_showLegendCheck = new QCheckBox("显示图例");
        m_showLegendCheck->setChecked(true);

        paramLayout->addWidget(polyLabel);
        paramLayout->addWidget(m_polyDegreeSpin);
        paramLayout->addWidget(leftLabel);
        paramLayout->addWidget(m_leftExpandSpin);
        paramLayout->addWidget(rightLabel);
        paramLayout->addWidget(m_rightExpandSpin);
        paramLayout->addWidget(m_showGridCheck);
        paramLayout->addWidget(m_showLegendCheck);
        paramLayout->addStretch();
        paramGroup->setLayout(paramLayout);

        // 输入输出区域
        QSplitter *ioSplitter = new QSplitter(Qt::Vertical);

        QGroupBox *inputGroup = new QGroupBox("输入数据 (以逗号、空格或换行分隔)");
        QVBoxLayout *inputLayout = new QVBoxLayout;
        m_inputTextEdit = new QTextEdit;
        m_inputTextEdit->setPlaceholderText("例如: 1.2, 2.3, 3.4, 4.5, 5.0, 5.0, 5.0, 4.8, 3.9, 2.1");
        inputLayout->addWidget(m_inputTextEdit);
        inputGroup->setLayout(inputLayout);

        QGroupBox *outputGroup = new QGroupBox("处理后数据");
        QVBoxLayout *outputLayout = new QVBoxLayout;
        m_outputTextEdit = new QTextEdit;
        m_outputTextEdit->setReadOnly(true);
        outputLayout->addWidget(m_outputTextEdit);
        outputGroup->setLayout(outputLayout);

        ioSplitter->addWidget(inputGroup);
        ioSplitter->addWidget(outputGroup);
        ioSplitter->setSizes(QList<int>() << 150 << 150);

        // 按钮区域
        QHBoxLayout *buttonLayout = new QHBoxLayout;
        m_processButton = new QPushButton("处理数据");
        m_processButton->setStyleSheet("QPushButton { background-color: #4CAF50; color: white; font-weight: bold; padding: 8px; }");
        m_clearButton = new QPushButton("清空");
        m_exampleButton = new QPushButton("加载示例");
        m_exportButton = new QPushButton("导出结果");

        buttonLayout->addWidget(m_processButton);
        buttonLayout->addWidget(m_clearButton);
        buttonLayout->addWidget(m_exampleButton);
        buttonLayout->addWidget(m_exportButton);
        buttonLayout->addStretch();

        // 图表区域
        QSplitter *plotSplitter = new QSplitter(Qt::Horizontal);
        m_originalPlot = new PlotWidget(nullptr, "原始数据");
        m_processedPlot = new PlotWidget(nullptr, "处理后数据");

        plotSplitter->addWidget(m_originalPlot);
        plotSplitter->addWidget(m_processedPlot);

        // 统计信息区域
        QGroupBox *statsGroup = new QGroupBox("统计信息");
        QHBoxLayout *statsLayout = new QHBoxLayout;

        m_statsLabel = new QLabel("未处理数据");
        statsLayout->addWidget(m_statsLabel);
        statsGroup->setLayout(statsLayout);

        // 添加到主布局
        mainLayout->addWidget(paramGroup);
        mainLayout->addWidget(ioSplitter, 1);
        mainLayout->addLayout(buttonLayout);
        mainLayout->addWidget(plotSplitter, 2);
        mainLayout->addWidget(statsGroup);

        // 状态栏
        m_statusBar = new QStatusBar;
        setStatusBar(m_statusBar);
        m_statusBar->showMessage("就绪");

        // 连接信号
        connect(m_showGridCheck, &QCheckBox::toggled, this, [this](bool checked) {
            m_originalPlot->setShowGrid(checked);
            m_processedPlot->setShowGrid(checked);
        });

        connect(m_showLegendCheck, &QCheckBox::toggled, this, [this](bool checked) {
            m_originalPlot->setShowLegend(checked);
            m_processedPlot->setShowLegend(checked);
        });
    }

    void setupMenu() {
        QMenuBar *menuBar = new QMenuBar(this);
        setMenuBar(menuBar);

        QMenu *fileMenu = menuBar->addMenu("文件");
        QAction *exportAction = new QAction("导出结果", this);
        exportAction->setShortcut(QKeySequence::Save);
        fileMenu->addAction(exportAction);
        fileMenu->addSeparator();
        QAction *exitAction = new QAction("退出", this);
        exitAction->setShortcut(QKeySequence::Quit);
        fileMenu->addAction(exitAction);

        QMenu *helpMenu = menuBar->addMenu("帮助");
        QAction *aboutAction = new QAction("关于", this);
        helpMenu->addAction(aboutAction);

        connect(exportAction, &QAction::triggered, this, &MainWindow::exportData);
        connect(exitAction, &QAction::triggered, this, &QMainWindow::close);
        connect(aboutAction, &QAction::triggered, this, &MainWindow::about);
    }

    void setupConnections() {
        connect(m_processButton, &QPushButton::clicked, this, &MainWindow::processData);
        connect(m_clearButton, &QPushButton::clicked, this, &MainWindow::clearData);
        connect(m_exampleButton, &QPushButton::clicked, this, &MainWindow::loadExampleData);
        connect(m_exportButton, &QPushButton::clicked, this, &MainWindow::exportData);
    }

    void updateOutput() {
        if (m_processedData.empty()) return;

        QString outputText;
        for (size_t i = 0; i < m_processedData.size(); i++) {
            outputText += QString::number(m_processedData[i], 'f', 4);
            if (i < m_processedData.size() - 1) {
                outputText += ", ";
                if ((i + 1) % 10 == 0) outputText += "\n";
            }
        }
        m_outputTextEdit->setPlainText(outputText);
    }

    void updateStatistics() {
        if (m_originalData.empty() || m_processedData.empty()) return;

        auto origStats = PeakProcessor::calculateStatistics(m_originalData);
        auto procStats = PeakProcessor::calculateStatistics(m_processedData);

        QString statsText = QString(
                                "原始数据: 点数=%1, 最小值=%2, 最大值=%3, 均值=%4, 标准差=%5 | "
                                "处理后数据: 点数=%6, 最小值=%7, 最大值=%8, 均值=%9, 标准差=%10")
                                .arg(static_cast<int>(origStats[4]))
                                .arg(origStats[0], 0, 'f', 4)
                                .arg(origStats[1], 0, 'f', 4)
                                .arg(origStats[2], 0, 'f', 4)
                                .arg(origStats[3], 0, 'f', 4)
                                .arg(static_cast<int>(procStats[4]))
                                .arg(procStats[0], 0, 'f', 4)
                                .arg(procStats[1], 0, 'f', 4)
                                .arg(procStats[2], 0, 'f', 4)
                                .arg(procStats[3], 0, 'f', 4);

        m_statsLabel->setText(statsText);
    }

private:
    // UI组件
    QTextEdit *m_inputTextEdit;
    QTextEdit *m_outputTextEdit;
    QPushButton *m_processButton;
    QPushButton *m_clearButton;
    QPushButton *m_exampleButton;
    QPushButton *m_exportButton;
    QSpinBox *m_polyDegreeSpin;
    QDoubleSpinBox *m_leftExpandSpin;
    QDoubleSpinBox *m_rightExpandSpin;
    QCheckBox *m_showGridCheck;
    QCheckBox *m_showLegendCheck;
    PlotWidget *m_originalPlot;
    PlotWidget *m_processedPlot;
    QLabel *m_statsLabel;
    QStatusBar *m_statusBar;

    // 数据
    std::vector<double> m_originalData;
    std::vector<double> m_processedData;
    std::vector<std::pair<int, int>> m_peakRegions;
private:
    Ui::MainWindow *ui;
};
#endif // MAINWINDOW_H
